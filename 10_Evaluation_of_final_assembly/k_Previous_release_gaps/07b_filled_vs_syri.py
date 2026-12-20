#!/usr/bin/env python3
"""07b — SyRI status of the KOREF1 sequence inside exactly placed N-gap intervals (NOTAL vs HDR vs other)."""
from collections import defaultdict
import pandas as pd
A = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
T = f"{A}/25_KOREFS1_Gap_Stratification/results/tables"
def merge(v):
    o = []
    for s, e in sorted(v):
        if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o
def ov(a, b):
    return sum(max(0, min(e, y) - max(s, x)) for s, e in a for x, y in b)
L = pd.read_csv(f"{T}/ngaps_lifted.tsv", sep="\t"); L = L[L.status.isin(["within", "between"]) & (L.r_end > L.r_start)]
rows = []
for (h, c), g in L.groupby(["hap", "chrom"]):
    iv = merge([[int(a), int(b)] for a, b in zip(g.r_start, g.r_end)])
    t = defaultdict(list)
    for l in open(f"{A}/11_KOREF_S1_Comparison/perchr/{h}/syri/{c}/koref1_vs_korefsv1_{h}_{c}_syri.out"):
        p = l.rstrip("\n").split("\t")
        if p[10] in ("NOTAL", "HDR") and p[0] != "-": t[p[10]].append([int(p[1]) - 1, int(p[2])])
    nt, hd = merge(t["NOTAL"]), merge(t["HDR"])
    rows.append(dict(hap=h, chrom=c, filled_bp=sum(e - s for s, e in iv), NOTAL_bp=ov(iv, nt), HDR_bp=ov(iv, hd), HDR_total=sum(e - s for s, e in hd)))
d = pd.DataFrame(rows); d["other_bp"] = d.filled_bp - d.NOTAL_bp - d.HDR_bp
d.to_csv(f"{T}/filled_exact_vs_syri.tsv", sep="\t", index=False)
print(d.groupby("hap")[["filled_bp", "NOTAL_bp", "HDR_bp", "other_bp", "HDR_total"]].sum() / 1e6)
print(d.sort_values("HDR_bp", ascending=False).head(12).to_string())
