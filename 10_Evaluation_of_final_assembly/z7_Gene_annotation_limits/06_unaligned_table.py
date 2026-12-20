#!/usr/bin/env python3
"""Presence of the two gene models without reference alignment, and of HLA-DRB4 / HLA-DRB5, in every haplotype (Figure 21H).
Input: work/unaligned/models.<assembly>.paf (05_unaligned_models.sh). For each query and target sequence, the union of aligned query bases (coverage)
and matches / alignment length (identity). Best target per query is kept; for GRCh38.p14 the primary chr6/chr19 and the alternative haplotypes are kept apart.
Output: results/unaligned_models_presence.tsv"""
import collections, os, glob
from pathlib import Path
A = Path(__file__).resolve().parent.parent; O = A / "work/unaligned"
QN = {"G0061361": "chr6 model (G0061361)", "G0037802": "chr19 model (G0037802)", "HLA-DRB4": "HLA-DRB4", "HLA-DRB5": "HLA-DRB5"}
rows = []
for f in sorted(O.glob("models.*.paf")):
    asm = f.name[7:-4]; d = collections.defaultdict(list)
    for l in open(f):
        x = l.rstrip("\n").split("\t"); q = next(k for k in QN if k in x[0]); grp = asm
        if asm == "GRCh38_p14": grp = "GRCh38 primary" if x[5].startswith("chr") else f"GRCh38 alt {x[5]}"
        d[(q, grp, x[5])].append((int(x[2]), int(x[3]), int(x[9]), int(x[10]), int(x[1]), int(x[7])))
    best = {}
    for (q, grp, t), v in d.items():
        v.sort(); cov = e0 = m = b = 0
        for s, e, mm, bl, ql, ts in v: cov += max(0, e - max(s, e0)); e0 = max(e0, e); m += mm; b += bl
        r = (q, grp, t, min(z[5] for z in v), round(cov / v[0][4], 3), round(m / b, 4))
        if (q, grp) not in best or r[4] > best[(q, grp)][4]: best[(q, grp)] = r
    grps = {g for _, g in best} | ({asm} if asm != "GRCh38_p14" else {"GRCh38 primary"})
    for g in sorted(grps):
        for q in QN:
            r = best.get((q, g), (q, g, ".", 0, 0.0, 0.0)); rows.append(r)
with open(A / "results/unaligned_models_presence.tsv", "w") as f:
    f.write("query\thaplotype\tsequence\tstart\tquery_coverage\tidentity\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
import pandas as pd
t = pd.read_csv(A / "results/unaligned_models_presence.tsv", sep="\t"); print(t.pivot_table(index="haplotype", columns="query", values="query_coverage", aggfunc="max").to_string())
