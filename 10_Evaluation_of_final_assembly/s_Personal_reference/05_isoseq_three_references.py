"""The same Iso-Seq reads on GRCh38, T2T-CHM13 and the KOREF1 diploid assembly: gene and cost (mismatched, inserted, deleted and clipped bases) of the primary alignment of every read.
Output: work/isoseq_reads.tsv.gz (one row per read), results/isoseq_by_gene.tsv"""
import collections, gzip, re, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; R = A.parents[3]; I = R / "20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects/rna_isoseq/p1-isoseq-allelic-koref-diploid-v1/align"; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/annotation/genes"
ANN = {"grch38": [(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "")], "chm13": [(R / "Resources/ReferenceGenome/CHM13/Gene_Annotation/chm13v2.0_RefSeq_Liftoff_v5.2.gff3", "")], "koref1": [(Z / "KOREF1_HAP1.genes.gff3.gz", "_h1"), (Z / "KOREF1_HAP2.genes.gff3.gz", "_h2")]}
def exons(k):
    d = collections.defaultdict(list)
    for f, sfx in ANN[k]:
        for l in (gzip.open(f, "rt") if str(f).endswith("gz") else open(f)):
            x = l.split("\t")
            if len(x) < 9 or x[2] != "exon": continue
            m = re.search(r"(?:^|;)(?:gene_name|gene|gene_symbol|source_gene_common_name)=([^;\n]+)", x[8])
            if m: d[x[0] + sfx, x[6]].append((int(x[3]) - 1, int(x[4]), m[1]))
    out = {}
    for c, v in d.items():
        v = sorted(set(v)); s = np.array([a for a, _, _ in v]); out[c] = (s, np.array([b for _, b, _ in v]), [n for *_, n in v], max(b - a for a, b, _ in v))
    return out
def run(a):
    k, smp = a; ex = exons(k); bam = pysam.AlignmentFile(str(A / f"work/{smp}.grch38.bam") if k == "grch38" else str(I / ("chm13" if k == "chm13" else "diploid") / f"{smp}.bam")); r = {}
    for x in bam:
        if x.is_unmapped or x.is_secondary or x.is_supplementary: continue
        ct = x.cigartuples; clip = sum(n for o, n in ct if o in (4, 5)); gap = max([n for o, n in ct if o == 3] or [0]); h = collections.Counter(); e = ex.get((x.reference_name, "-" if x.is_reverse else "+"))
        if e:
            for s, t in x.get_blocks():
                i, j = np.searchsorted(e[0], s - e[3]), np.searchsorted(e[0], t); w = {}
                for q in range(i, j):
                    o = min(t, e[1][q]) - max(s, e[0][q])
                    if o > 0: w[e[2][q]] = max(w.get(e[2][q], 0), o)
                h.update(w)
        g = min(h, key=lambda n: (-h[n], n.startswith("ENSG") or n.startswith("LOC"), len(n))) if h else "none"
        r[x.query_name] = (g, x.reference_name, x.reference_start, x.reference_end, x.mapping_quality, x.get_tag("NM") + clip, gap)
    return k, smp, r
if __name__ == "__main__":
    S = ["blood_2018", "blood_2023", "cellline_2018"]; D = {}
    with Pool(9) as P:
        for k, s, r in P.imap_unordered(run, [(k, s) for k in ANN for s in S]): D[k, s] = r; print(k, s, len(r), flush=True)
    rows = []
    for s in S:
        for n, v in D["koref1", s].items(): rows.append((s, n, *v, *D["grch38", s].get(n, ("unmapped", "", 0, 0, 0, np.nan, 0)), *D["chm13", s].get(n, ("unmapped", "", 0, 0, 0, np.nan, 0))))
    F = "gene chr start end mapq cost gap".split(); t = pd.DataFrame(rows, columns=["sample", "read"] + [f"{k}_{f}" for k in ("K", "G", "C") for f in F]); t.to_csv(A / "work/isoseq_reads.tsv.gz", sep="\t", index=False)
    t["dG"], t["dC"] = t.G_cost - t.K_cost, t.C_cost - t.K_cost; print(t[["K_cost", "G_cost", "C_cost"]].describe()); t["hap"] = t.K_chr.str[-2:]
    for x in ("G", "C"): t["mis" + x] = (t[x + "_gene"] != t.K_gene) & ~t.K_gene.isin(["none"])
    b = t.groupby("K_gene").agg(n=("read", "size"), h1=("hap", lambda v: (v == "_h1").sum()), K=("K_cost", "median"), G=("G_cost", "median"), C=("C_cost", "median"), worseG=("dG", lambda v: (v >= 20).sum()), worseC=("dC", lambda v: (v >= 20).sum()), misG=("misG", "sum"), misC=("misC", "sum"), topG=("G_gene", lambda v: v.value_counts().index[0]), topC=("C_gene", lambda v: v.value_counts().index[0])); b.sort_values("worseG", ascending=False).to_csv(A / "results/isoseq_by_gene.tsv", sep="\t")
    both = t[(t.dG >= 20) & (t.dC >= 20)]; print("reads", len(t), "| >=20 bases worse on GRCh38", (t.dG >= 20).sum(), "on CHM13", (t.dC >= 20).sum(), "on both", len(both)); print("better on refs", (t.dG <= -20).sum(), (t.dC <= -20).sum())
    print(b[(b.n >= 10)].assign(m=lambda d: np.minimum(d.worseG, d.worseC)).sort_values("m", ascending=False).head(60).to_string())
