"""One row per gene: allelic RNA (short reads, blood; Iso-Seq), promoter 5mC, CpG number and ATAC-seq of each KOREF1 haplotype.
Inputs (read-only): haplotype-resolved alignments of the multi-omic data. Promoter = PLS cCRE pair (paired between the haplotypes) that overlaps or lies within 1 kb of the gene start, extended by 500 bp. Output: work/gene_table.tsv"""
import collections, glob, gzip, sys
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; R = A.parents[3]; W = R / "20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects"; C = R / "20_Projects/P4_Haplotype_Multiomics/work/04_coupling_tests/p4a-functional-element-cis-v1/functional_element_pairs.tsv.gz"
e = pd.read_csv(C, sep="\t", low_memory=False, usecols=["element_type", "element_subtype", "stable_element_id", "anchor_chrom", "anchor_start", "anchor_end", "hap1_chrom", "hap1_start", "hap1_end", "hap2_chrom", "hap2_start", "hap2_end", "strand", "gene_name", "gene_type"])
g = e[(e.element_type == "gene")].copy(); p = e[e.element_subtype == "PLS"].copy()
g["tss"] = np.where(g.strand == "-", g.anchor_end, g.anchor_start)
pl = collections.defaultdict(list)
for r in p.itertuples(): pl[r.anchor_chrom].append((r.anchor_start, r.anchor_end, r))
for c in pl: pl[c].sort(key=lambda x: x[0])
st = {c: np.array([x[0] for x in v]) for c, v in pl.items()}
rows = []
for r in g.itertuples():
    if r.anchor_chrom not in pl: continue
    v = pl[r.anchor_chrom]; i = np.searchsorted(st[r.anchor_chrom], r.tss - 1500); k = []
    while i < len(v) and v[i][0] < r.tss + 1000:
        if v[i][1] > r.tss - 1000: k.append(v[i][2])
        i += 1
    if not k: continue
    f = lambda h: (getattr(k[0], f"hap{h}_chrom"), min(getattr(x, f"hap{h}_start") for x in k) - 500, max(getattr(x, f"hap{h}_end") for x in k) + 500)
    a, b = f(1), f(2)
    if a[2] - a[1] > 8000 or b[2] - b[1] > 8000: continue
    rows.append((r.gene_name, r.gene_type, r.anchor_chrom, r.tss, r.strand, min(x.anchor_start for x in k) - 500, max(x.anchor_end for x in k) + 500, *a, *b))
t = pd.DataFrame(rows, columns="gene type chrom tss strand ps pe c1 s1 e1 c2 s2 e2".split()).drop_duplicates("gene"); print(len(t), "genes with a promoter")
# 5mC: modified / valid calls of 11 flow cells, and CpG number
for h in (1, 2):
    fa = pysam.FastaFile(str(R / f"20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly/KOREF1_HAP{h}.fa.gz")); mod, val = np.zeros(len(t)), np.zeros(len(t)); t[f"cpg{h}"] = [fa.fetch(c, max(0, s), x).upper().count("CG") for c, s, x in zip(t[f"c{h}"], t[f"s{h}"], t[f"e{h}"])]
    for c in t[f"c{h}"].unique():
        L = fa.get_reference_length(c); m, n = np.zeros(L + 2), np.zeros(L + 2)
        for f in glob.glob(str(W / f"methyl_ont/p1-ont-duplex-dualref-v1/pileup/*/hap{h}ref/{c}.hp{h}.cpg.bedmethyl")):
            d = pd.read_csv(f, sep="\t", header=None, usecols=[1, 3, 9, 11]); d = d[d[3] == "m"]; np.add.at(m, d[1].values + 1, d[11].values); np.add.at(n, d[1].values + 1, d[9].values)
        m, n = np.cumsum(m), np.cumsum(n); i = np.where(t[f"c{h}"] == c)[0]; a, b = t[f"s{h}"].values[i].clip(0), t[f"e{h}"].values[i]; mod[i], val[i] = m[b] - m[a], n[b] - n[a]
    t[f"m{h}"] = np.where(val >= 20, 100 * mod / np.maximum(val, 1), np.nan); t[f"n{h}"] = val
print("methylation done", flush=True)
# RNA: phASER gene counts, one date per column; a = hap1 is checked with Iso-Seq below
D = [pd.read_csv(f, sep="\t", usecols=["name", "aCount", "bCount"]).groupby("name").sum() for f in glob.glob(str(W / "rna_ase/p1b-rna-phaser-v1/gene_ae/*blood*.tsv"))]
a = pd.concat([d.aCount for d in D], axis=1, keys=range(len(D))).fillna(0); b = pd.concat([d.bCount for d in D], axis=1, keys=range(len(D))).fillna(0).reindex(a.index)
q = pd.DataFrame(dict(ra=a.sum(axis=1), rb=b.sum(axis=1), lib=((a + b) >= 10).sum(axis=1), libA=(((a + b) >= 10) & (a > b)).sum(axis=1))); t = t.merge(q, left_on="gene", right_index=True, how="left")
for s in ("blood_2018", "blood_2023", "cellline_2018"):
    d = pd.read_csv(W / f"rna_isoseq/p1-isoseq-allelic-koref-diploid-v1/stats/{s}.gene_ase.tsv", sep="\t").groupby("gene_name")[["hap1_reads", "hap2_reads"]].sum().add_prefix(s + "_"); t = t.merge(d, left_on="gene", right_index=True, how="left")
d = pd.read_csv(W / "atac/p1-atac-asca-koref-dualref-v1/statistics/atac_asca.tsv", sep="\t"); X = []
for r in t.itertuples():
    k = d[(d.chrom == r.chrom) & (d.end > r.ps) & (d.start < r.pe)] if False else None
by = {c: x.sort_values("start") for c, x in d.groupby("chrom")}
for r in t.itertuples():
    x = by.get(r.chrom); i, j = (np.searchsorted(x.start.values, r.ps - 3000), np.searchsorted(x.start.values, r.pe)) if x is not None else (0, 0)
    y = x.iloc[i:j] if x is not None else None; y = y[y.end > r.ps] if y is not None else None
    X.append((y.hap1_fragments.sum(), y.hap2_fragments.sum(), y.fdr.min()) if y is not None and len(y) else (0, 0, np.nan))
t[["at1", "at2", "at_fdr"]] = X; t.to_csv(A / "work/gene_table.tsv", sep="\t", index=False, float_format="%.4g")
z = t[(t.blood_2023_hap1_reads + t.blood_2023_hap2_reads >= 20) & (t.ra + t.rb >= 200)]; x = np.log2((z.blood_2023_hap1_reads + 1) / (z.blood_2023_hap2_reads + 1)); y = np.log2((z.ra + 1) / (z.rb + 1)); print("Iso-Seq vs short reads, correlation", np.corrcoef(x, y)[0, 1], len(z))
