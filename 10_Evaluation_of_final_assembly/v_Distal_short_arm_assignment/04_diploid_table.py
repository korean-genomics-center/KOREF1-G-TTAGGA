"""Contacts of acrocentric short-arm segments with the ten long arms after competitive placement on both haplotypes (03_diploid_remap.sh)."""
import collections, csv, sys
from pathlib import Path
A = Path(__file__).resolve().parents[1]; R = A.parents[3]; TAG = sys.argv[1] if len(sys.argv) > 1 else "work"; W = A / TAG; SFX = TAG.replace("work", ""); SFX = "_" + SFX if SFX else ""; OUT = A / "results"
FAI = R / "Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta.fai"
Q = {"chr13": 96.0e6, "chr14": 88.5e6, "chr15": 82.0e6, "chr21": 33.8e6, "chr22": 35.6e6}      # long-arm length, as in 01_contacts.sh
L = {l.split()[0]: int(l.split()[1]) for l in open(FAI)}; S = {}; LO = {}
for h in (1, 2):
    d = collections.defaultdict(list)
    for l in open(OUT / f"arrays.{h}.tsv"): c, a, b = l.split(); d[c].append((int(a), int(b)))
    for c, v in d.items():
        k = f"{c}_Hap{h}"; v.sort(); s = [(0, v[0][0], "distal")]
        if len(v) == 2: s.append((4_450_000, v[1][0], "between"))
        s.append((v[-1][1], v[-1][1] + 2_000_000, "proximal")); S[k] = s; b = L[k] - Q[c] + 2e6; LO[k] = (b, b + 28e6)
name = lambda k: ("pat " if k.endswith("1") else "mat ") + k.split("_")[0]
def seg(c, p):
    for a, b, n in S.get(c, ()):
        if a <= p < b: return f"{name(c)} {n}"
def lo(c, p): return name(c) if c in LO and LO[c][0] <= p < LO[c][1] else None
def load(m, mq):
    d = {}
    for l in open(W / f"p{m}.tsv"):
        n, c, p, q, nm, ln = l.split("\t")
        if int(q) >= mq and c in S: d[n] = (c, int(p))
    return d
ARMS = [f"{p} {c}" for c in Q for p in ("pat", "mat")]
for mq in (20, 40):
    r1, r2 = load(1, mq), load(2, mq); K = collections.defaultdict(collections.Counter); G = collections.defaultdict(collections.Counter); n = 0
    for x in r1.keys() & r2.keys():
        a, b = r1[x], r2[x]; n += 1
        for u, v in ((a, b), (b, a)):
            s = seg(*u)
            if not s: continue
            q = lo(*v); t = seg(*v)
            if q: K[s][q] += 1
            if t and t != s: G[s][t] += 1
    segs = sorted(K, key=lambda s: (s.split()[2] != "distal", s.split()[2], s)); tot = sum(sum(v.values()) for v in K.values())
    col = {a: sum(K[s][a] for s in segs) for a in ARMS}
    print(f"\n## MAPQ >= {mq}: pairs with both mates placed {n}; own = own long arm, same haplotype")
    rows = []
    for s in segs:
        t = sum(K[s].values()); own = " ".join(s.split()[:2]); oe = {a: (K[s][a] / t) / (col[a] / tot) if col[a] else 0 for a in ARMS}
        rk = sorted(ARMS, key=lambda a: -K[s][a])
        rows.append([s, t, f"{100*K[s][own]/t:.1f}", rk.index(own) + 1, "; ".join(f"{a} {100*K[s][a]/t:.1f}%" for a in rk[:3]), *(f"{100*K[s][a]/t:.2f}" for a in ARMS)])
    hd = ["segment", "contacts_with_long_arms", "own_percent", "rank_of_own", "top3", *ARMS]
    with open(OUT / f"diploid_share_mapq{mq}{SFX}.tsv", "w") as f: w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(hd); w.writerows(rows)
    for r in rows: print(*r[:5], sep="\t")
    with open(OUT / f"diploid_short_arm_mapq{mq}{SFX}.tsv", "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["segment", *segs])
        for s in segs: w.writerow([s, *(G[s][t] for t in segs)])
    print("short arm vs short arm, top 4")
    for s in segs: print(s, "; ".join(f"{a} {b}" for a, b in G[s].most_common(4)), sep="\t")
