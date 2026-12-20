#!/usr/bin/env python3
"""07d — alignment gaps (SyRI NOTAL, 997) and exactly placed N-gap intervals: sizes, overlap and union."""
import pandas as pd
T = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification/results/tables"
R = pd.read_csv(f"{T}/SuppTable_unaligned_regions_997.tsv", sep="\t")
N = pd.read_csv(f"{T}/SuppTable_prev_Ngaps_filled.tsv", sep="\t")
N = N[N.placement.isin(["within", "between"]) & (N.end > N.start)]
def merge(v):
    o = []
    for s, e in sorted(v):
        if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o
def size(v): return sum(e - s for s, e in v)
rows = []
for h in ("Paternal", "Maternal"):
    a = b = u = 0
    for c in R.chrom.unique():
        x = merge(R[(R.haplotype == h) & (R.chrom == c)][["start", "end"]].values.tolist())
        y = merge(N[(N.haplotype == h) & (N.chrom == c)][["start", "end"]].values.tolist())
        a += size(x); b += size(y); u += size(merge([list(i) for i in x + y]))
    rows.append(dict(haplotype=h, alignment_gap_bp=a, N_gap_interval_bp=b, shared_bp=a + b - u, union_bp=u))
d = pd.DataFrame(rows); d.loc[2] = ["Both"] + d.iloc[:, 1:].sum().tolist()
d.to_csv(f"{T}/two_gap_types_union.tsv", sep="\t", index=False); print(d.to_string())
print(R.length_bp.describe()); print("share of bp in regions >=1 Mb", R[R.length_bp >= 1e6].length_bp.sum() / R.length_bp.sum(), (R.length_bp >= 1e6).sum())
o = R[R.context.isin(["beyond previous scaffold end", "no N-gap"])]; print("no N-gap evidence", len(o), o.length_bp.sum())
o = R[R.context.str.startswith("N-gap")]; print("with", len(o), o.length_bp.sum())
