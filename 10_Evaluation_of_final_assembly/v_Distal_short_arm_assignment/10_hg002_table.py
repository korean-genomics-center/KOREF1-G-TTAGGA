"""HG002 control: partner chromosome of each distal short arm, counted as in script 06 (contacts with everything beyond the rDNA array; MAPQ >= 20, pairs unique by position)."""
import collections, csv
from pathlib import Path
A = Path(__file__).resolve().parent.parent; W = A / "work_hg002"; L = "HG002.HiC_1_S1"
nm = dict(l.rstrip("\n").split("\t") for l in open(W / "names.tsv")); acro = [l.strip() for l in open(W / "acro.txt")]; ln = {f[0]: int(f[1]) for f in (l.split("\t") for l in open(W / "dip.fa.fai"))}
H = collections.defaultdict(list)
for l in open(W / "unit_hits.tsv"): f = l.split("\t"); H[f[0]].append((int(f[1]), int(f[2])))
S = {}
for c in acro:      # hits closer than 100 kb form one array; arrays of at least 20 kb of hits
    g = []
    for s, e in sorted(H[c]):
        if g and s - g[-1][1] < 100000: g[-1][1] = max(g[-1][1], e); g[-1][2] += e - s
        else: g.append([s, e, e - s])
    S[c] = [x for x in g if x[2] >= 20000]; print(nm[c], ln[c], "arrays", S[c] or "none", "small", len(g) - len(S[c]))
def load(m, q):
    d, bad = {}, set()
    for l in open(W / f"{L}.p{m}.tsv"):
        r, c, p, mq, *_ = l.split("\t")
        if r in d: bad.add(r)
        elif int(mq) >= q: d[r] = (c, int(p))
    for r in bad: d.pop(r, None)
    return d
OUT = []
for q in (20, 40):
    a1, a2 = load(1, q), load(2, q); seen = set(); K = collections.defaultdict(lambda: collections.defaultdict(list))
    for x in a1.keys() & a2.keys():
        a, b = a1[x], a2[x]; k = tuple(sorted((a, b)))
        if k in seen: continue
        seen.add(k)
        for u, v in ((a, b), (b, a)):
            if S[u[0]] and S[v[0]] and u[1] < S[u[0]][0][0] and v[1] > S[v[0]][-1][1]: K[u[0]][v[0]].append((u[1], v[1]))
    for c in acro:
        if not S[c]: continue
        t = sum(map(len, K[c].values())); o = sorted(K[c].items(), key=lambda z: -len(z[1])); own = len(K[c].get(c, [])); dist = S[c][0][0]
        OUT.append([q, nm[c], f"{dist/1e6:.2f}", t, f"{100*own/t:.0f}" if t else "", nm[o[0][0]] if o else "", f"{100*len(o[0][1])/t:.0f}" if t else "", f"{len({p//100000 for p,_ in o[0][1]})}/{len({z//100000 for _,z in o[0][1]})}" if o else "", "; ".join(f"{nm[k]} {100*len(v)/t:.0f}" for k, v in o[1:4])])
hd = ["MAPQ", "arm", "distal_Mb", "contacts", "assigned_%", "top_partner", "top_%", "top_100kb_bins(arm/partner)", "next_three_%"]
with open(A / "results/hg002_distal_partner.tsv", "w") as f: w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(hd); w.writerows(OUT)
print(*hd, sep="\t"); [print(*r, sep="\t") for r in OUT]
