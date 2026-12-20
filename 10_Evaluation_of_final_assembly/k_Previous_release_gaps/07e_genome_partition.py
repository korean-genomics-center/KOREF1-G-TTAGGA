#!/usr/bin/env python3
"""07e — non-overlapping status of every KOREF1-G-TTAGGA base versus KOREF-S1 v2.1 (SyRI), for the Figure 10.
Priority: alignment gap (NOTAL) > highly diverged (HDR) > inversion (INV) > translocation (TRANS, INVTR) > duplication (DUP, INVDP) > collinear.
Output: results/tables/genome_partition_vs_previous.tsv (per chromosome), results/tables/hdr_structural_records.tsv, """
from collections import defaultdict
import pandas as pd
A = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
T = f"{A}/25_KOREFS1_Gap_Stratification/results/tables"
GRP = {"NOTAL": "alignment_gap", "HDR": "HDR", "INV": "inversion", "TRANS": "translocation", "INVTR": "translocation", "DUP": "duplication", "INVDP": "duplication"}
ORD = ["alignment_gap", "HDR", "inversion", "translocation", "duplication"]
def merge(v):
    o = []
    for s, e in sorted(v):
        if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o
size = lambda v: sum(e - s for s, e in v)
chrT = pd.read_csv(f"{T}/notal_chr_by_class_bp.tsv", sep="\t")
rows, rec = [], []
for r in chrT.itertuples():
    d = defaultdict(list)
    for l in open(f"{A}/11_KOREF_S1_Comparison/perchr/{r.hap}/syri/{r.chrom}/koref1_vs_korefsv1_{r.hap}_{r.chrom}_syri.out"):
        p = l.rstrip("\n").split("\t")
        if p[10] in GRP and p[0] != "-":
            s, e = int(p[1]) - 1, int(p[2]); d[GRP[p[10]]].append([s, e])
            if p[10] != "NOTAL":
                rec.append(dict(haplotype={"hap1": "Paternal", "hap2": "Maternal"}[r.hap], chrom=r.chrom, start=s, end=e, length_bp=e - s, type=GRP[p[10]], syri_type=p[10],
                                prev_start=min(int(p[6]), int(p[7])) - 1, prev_end=max(int(p[6]), int(p[7]))))
    used, n, o = [], 0, dict(haplotype={"hap1": "Paternal", "hap2": "Maternal"}[r.hap], chrom=r.chrom, length_bp=r.chrom_len_bp)
    for k in ORD:
        used = merge([list(x) for x in used + d[k]]); o[k] = size(used) - n; n = size(used)
    o["collinear"] = r.chrom_len_bp - n
    assert o["alignment_gap"] == r.total_bp
    rows.append(o)
g = pd.DataFrame(rows); g.to_csv(f"{T}/genome_partition_vs_previous.tsv", sep="\t", index=False)
rec = pd.DataFrame(rec); rec.to_csv(f"{T}/hdr_structural_records.tsv", sep="\t", index=False)
s = g.groupby("haplotype").sum(numeric_only=True); print((s / 1e6).round(2).to_string()); print((100 * s.div(s.length_bp, axis=0)).round(2).to_string())
print(rec.groupby(["haplotype", "type"]).length_bp.agg(["size", "sum", "max"]).to_string())
print(rec[(rec.type != "HDR")].sort_values("length_bp", ascending=False).head(8).to_string())
