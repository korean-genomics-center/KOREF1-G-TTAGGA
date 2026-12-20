"""ATAC reads, genes and haplotype differences for the overview figure; per-gene table on four sequences. Output: work/layers_more.json, results/gene_differences.tsv"""
import glob, json, re, subprocess
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; P4 = R / "20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects"; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; REF = ("grch38", "chm13")
t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0); cv = set(pd.read_csv(W / "clinvar_path.tsv", sep="\t", names=["g", "p"]).g); U = {k: pd.read_csv(A / f"work/unaligned_{k}.tsv", sep="\t") for k in REF}; J = {}
def atac(a):
    b, h = a; f = pysam.AlignmentFile(b); n = []
    for k in REF:
        u = U[k][U[k].hap == f"hap{h}"]; n.append(np.array([sum(1 for r in f.fetch(c, s, e) if r.mapping_quality >= 30 and not r.flag & 0x904 and s <= r.reference_start < e) for c, s, e in zip(u.chrom, u.start, u.end)]))
    return h, n, f.mapped
def genes(k):
    out = {}
    for h in ("hap1", "hap2"):
        u = {c: x.sort_values("start") for c, x in U[k][U[k].hap == h].groupby("chrom")}
        for g, p in t["pos_" + h].items():
            m = re.match(r"(\S+):(\d+)-(\d+)", str(p))
            if not m or m[1] not in u: continue
            s, e = int(m[2]), int(m[3]); x = u[m[1]]; i = (x.end > s) & (x.start < e)
            if i.any(): out[g, h] = int((np.minimum(x.end[i], e) - np.maximum(x.start[i], s)).sum())
    return out
if __name__ == "__main__":
    B = [(b, h) for h in (1, 2) for b in sorted(glob.glob(str(P4 / f"atac/p1-atac-asca-koref-dualref-v1/dedup/hap{h}ref/*.bam")))]; S = {(h, k): 0 for h in (1, 2) for k in REF}; tot = {1: 0, 2: 0}
    with Pool(min(40, len(B))) as P:
        for h, n, m in P.imap_unordered(atac, B):
            tot[h] += m
            for k, v in zip(REF, n): S[h, k] = S[h, k] + v
    for k in REF:
        J[f"atac_{k}"] = {h: int(S[h, k].sum()) for h in (1, 2)}; op = 0
        for h in (1, 2): u = U[k][U[k].hap == f"hap{h}"]; L = (u.end - u.start).to_numpy(); rate = S[h, k] / L; bg = tot[h] / 3e9; op += int((rate >= 5 * bg).sum()); U[k].loc[U[k].hap == f"hap{h}", "atac"] = S[h, k]
        J[f"atac_open_{k}"] = op; U[k].to_csv(A / f"work/unaligned_{k}.tsv", sep="\t", index=False); g = genes(k); G = {x for x, _ in g}; J[f"genes_{k}"] = len(G); J[f"disease_{k}"] = len(G & cv)
    I = pd.read_csv(A / "work/isoseq_reads.tsv.gz", sep="\t", low_memory=False); a, b = I.G_cost - I.K_cost >= 20, I.C_cost - I.K_cost >= 20; J["iso_grch38"], J["iso_chm13"], J["iso_both"], J["iso_n"] = int(a.sum()), int(b.sum()), int((a & b).sum()), len(I); J["isogenes_grch38"], J["isogenes_chm13"] = [int((I[x & (I.K_gene != "none")].groupby("K_gene").size() >= 2).sum()) for x in (a, b)]
    q = pd.read_csv(A / "work/gene_table.tsv", sep="\t", low_memory=False); q = q[q.chrom != "chrX"].drop_duplicates("gene"); r = q[(q.ra + q.rb >= 200)]; J["ase"] = int((np.abs(np.log2((r.ra + 1) / (r.rb + 1))) >= 1).sum()); J["ase_n"] = len(r); J["prom"] = int((np.abs(q.m1 - q.m2) >= 15).sum()); J["prom_n"] = int((q.m1 - q.m2).notna().sum())
    s = pd.read_csv(P4 / "atac/p1-atac-asca-koref-dualref-v1/statistics/atac_asca.tsv", sep="\t"); J["atac_allelic"] = int((s.fdr < .05).sum()); J["atac_tested"] = int((s.state != "insufficient").sum()); print(s.state.value_counts().to_dict()); print(json.dumps(J, indent=1)); (A / "work/layers_more.json").write_text(json.dumps(J))
    GG = "KMT2C SAR1B NXN TBCD ARHGEF18 RTEL1 LPA GALNS CDK19 RERE ACTN2 TBCK PMS2 SMN1 LCLAT1 GSTM1 APOBEC3A APOBEC3B HLA-DRB1 HLA-A HLA-C NPIPB5 YBEY SIRPA UBXN11 GP1BA MUC1 CYP2D6 UGT2B17 KCNJ18 CBS U2AF1 ABCA7 CACNA1C SULT1A1 NBPF12 EIF4A3 GP6 HP CES1 TUBB8".split(); FA = {"hap1": Z / "KOREF1_HAP1.fa.gz", "hap2": Z / "KOREF1_HAP2.fa.gz", "grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}; F = {k: pysam.FastaFile(str(v)) for k, v in FA.items()}; rows = []
    I["a"], I["b"] = a, b; ig = I.groupby("K_gene").agg(n=("read", "size"), wG=("a", "sum"), wC=("b", "sum"))
    for g in GG:
        if g not in t.index: print("no", g); continue
        o = [g, g in cv]
        for k in FA: m = re.match(r"(\S+):(\d+)-(\d+)", str(t.loc[g, "pos_" + k])); sq = F[k].fetch(m[1], int(m[2]), int(m[3])).upper() if m else ""; o += [len(sq), sq.count("CG"), t.loc[g, "cn_" + k], t.loc[g, "id_" + k]]
        o += [int(ig[c].get(g, 0)) for c in ("n", "wG", "wC")] + [t.loc[g, c] for c in ("G_h1", "G_h2", "C_h1", "C_h2", "G_foreign1", "G_foreign2", "C_foreign1", "C_foreign2")]; rows.append(o)
    v = pd.DataFrame(rows, columns=["gene", "clinvar"] + [f"{a}_{k}" for k in FA for a in ("len", "cpg", "cn", "id")] + "iso wG wC G1 G2 C1 C2 Gf1 Gf2 Cf1 Cf2".split()); v.to_csv(A / "results/gene_differences.tsv", sep="\t", index=False); pd.set_option("display.width", 300); print(v.to_string())
