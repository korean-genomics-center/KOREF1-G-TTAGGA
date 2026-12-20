"""Partner chromosome of each distal short arm: contacts with everything beyond the last rDNA array of the ten acrocentric chromosomes (MAPQ >= 20, pairs unique by position), both Hi-C libraries."""
import collections, csv
from pathlib import Path
F = Path(__file__).with_name("04_diploid_table.py"); g = {"__file__": str(F)}; import sys; sys.argv = ["x"]; exec(F.read_text().split("ARMS = [")[0], g)
OUT = []
for tag, lib in (("work", "2024 PBMC"), ("work2019", "2019 LCL")):
    g["W"] = g["A"] / tag; r1, r2 = g["load"](1, 20), g["load"](2, 20); K = collections.defaultdict(lambda: collections.defaultdict(list)); seen = set()
    for x in r1.keys() & r2.keys():
        a, b = r1[x], r2[x]; k = tuple(sorted((a, b)))
        if k in seen: continue
        seen.add(k)
        for u, v in ((a, b), (b, a)):
            s = g["seg"](*u)
            if s and v[1] > g["S"][v[0]][-1][0]: K[s][g["name"](v[0])].append((u[1], v[1]))
    for s in sorted(K):
        if s.endswith("proximal"): continue
        t = sum(map(len, K[s].values())); own = " ".join(s.split()[:2]); o = sorted(K[s].items(), key=lambda z: -len(z[1])); a, v = o[0]
        OUT.append([lib, s, t, own, f"{100*len(K[s].get(own, []))/t:.0f}", a, len(v), f"{100*len(v)/t:.0f}", f"{len({p//100000 for p,_ in v})}/{len({q//100000 for _,q in v})}", "; ".join(f"{a} {100*len(v)/t:.0f}" for a, v in o[1:4])])
hd = ["library", "segment", "contacts", "assigned", "assigned_%", "top_partner", "top_n", "top_%", "top_100kb_bins(arm/partner)", "next_three_%"]
with open(g["OUT"] / "distal_partner_both_libraries.tsv", "w") as f: w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(hd); w.writerows(OUT)
for r in OUT: print(*r, sep="\t")
