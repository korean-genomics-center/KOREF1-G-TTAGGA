#!/usr/bin/env python3
"""Where the k-mers without read support lie and what QV is without them (hybrid Illumina+HiFi, each k-mer >1x; analysis 28).
Extends analysis 39 with (i) the sequence each terminal k-mer sits in, (ii) QV outside 3-kb ends with the denominator reduced
accordingly, and (iii) QV outside the known-issues track. Outputs results/qv_*.tsv"""
import collections, math
from pathlib import Path
import numpy as np, pysam
O = Path(__file__).resolve().parent.parent; A = O.parent
F = "/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
B = str(A / "28_QV_RawReads_k21_k31/work/qv/k{}/final_merqury/hybrid_gt1/final.{}_only.bed")
TOT = {31: {"hap1": 2914486222, "hap2": 3029134279}, 21: {"hap1": 2914486452, "hap2": 3029134509}}
END = 3000; rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
ROT = {"TTAGGG"[i:] + "TTAGGG"[:i] for i in range(6)}
def cover(s, n, test):
    c = np.zeros(len(s), bool)
    for i in range(len(s) - n + 1):
        if test(s[i:i + n]): c[i:i + n] = True
    return c.mean()
def context(q):           # q: G-rich-strand sequence, 31-mer +-100 bp
    if cover(q, 6, ROT.__contains__) >= .5: return "TTAGGG repeat"
    if q.count("G") / len(q) >= .6: return "G-rich degenerate repeat"
    if cover(q, 3, lambda x: x == "GTT") >= .35: return "GTT-rich degenerate repeat"
    return "other"
qv = lambda n, t, k: -10 * math.log10(1 - (1 - n / t) ** (1 / k))
R, CX, BIN, EN, IN = [], *(collections.Counter() for _ in range(4)); chrom = []
for k in (31, 21):
    for h in ("hap1", "hap2"):
        fa = pysam.FastaFile(F % h); L = dict(zip(fa.references, fa.lengths)); tr = np.load(O / f"work/track_{h}.npz")
        P = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(B.format(k, h))]
        T = TOT[k][h]; assert sum(n - k + 1 for n in L.values()) == T
        d = np.array([min(s, L[c] - e) for c, s, e in P]); term = d < END
        ts = {c: tr[c] for c in tr.files}
        intr = np.array([bool(len(ts[c]) and ((ts[c][:, 0] < e) & (ts[c][:, 1] > s)).any()) for c, s, e in P])
        tb = sum(int((v[:, 1] - v[:, 0]).sum()) for v in ts.values() if len(v)); eb = 2 * END * len(L)
        R.append((h, k, len(P), int(term.sum()), f"{100*term.mean():.1f}", int(intr.sum()), f"{100*intr.mean():.1f}", f"{qv(len(P),T,k):.2f}", f"{qv(int((~term).sum()),T-eb,k):.2f}", f"{qv(int((~intr).sum()),T-tb,k):.2f}", tb, f"{100*tb/T:.3f}"))
        if k == 31:
            cc = collections.Counter(); ct = collections.Counter()
            for (c, s, e), t, dd in zip(P, term, d):
                cc[c] += 1; ct[c] += t; BIN[h, int(dd // 250) if dd < 20000 else 80] += 1
                if t:
                    q = fa.fetch(c, max(0, s - 100), min(L[c], e + 100)).upper(); q = rc(q) if s < L[c] / 2 else q
                    x = context(q); CX[h, x] += 1; EN[h, c, "p" if s < L[c] / 2 else "q", x] += 1
                else:
                    q = fa.fetch(c, max(0, s - 100), min(L[c], e + 100)).upper(); pur = max(q.count("G") + q.count("A"), q.count("C") + q.count("T")) / len(q); gc = (q.count("G") + q.count("C")) / len(q)
                    IN[h, "GA/CT-rich (>=80%)" if pur >= .8 else "GC-rich (>=65%)" if gc >= .65 else "other"] += 1
            for c in L: chrom.append((h, c, cc[c], ct[c], cc[c] - ct[c]))
def w(fn, hd, X):
    with open(O / "results" / fn, "w") as f: f.write("\t".join(hd.split()) + "\n"); [f.write("\t".join(map(str, x)) + "\n") for x in X]
w("qv_with_without.tsv", "hap k n_unsupported n_in_3kb_ends pct_ends n_in_track pct_track QV_all QV_without_3kb_ends QV_outside_track track_bp track_pct", R)
w("qv_end_context.tsv", "hap context n_31mers", [(*k, v) for k, v in sorted(CX.items())])
w("qv_interior_context.tsv", "hap context n_31mers", [(*k, v) for k, v in sorted(IN.items())]); print(dict(IN))
w("qv_end_context_by_end.tsv", "hap chrom arm context n_31mers", [(*k, v) for k, v in sorted(EN.items())])
w("qv_distance_bins250.tsv", "hap bin n", [(*k, v) for k, v in sorted(BIN.items())])
w("qv_per_chromosome.tsv", "hap chrom n_31mers in_3kb_ends elsewhere", chrom)
for r in R: print(*r)
print(dict(CX)); print({h: sum(v for (a, b), v in BIN.items() if a == h and b < 80) for h in ("hap1", "hap2")})
# read depth over the terminal unsupported 31-mers (any MAPQ, primary)
for p in ("hifi", "ont"):
    dep = collections.defaultdict(dict)
    for l in open(O / f"work/{p}.ends6k.depth"): a, b, v = l.split(); dep[a][int(b) - 1] = int(v)
    for h in ("hap1", "hap2"):
        v = []
        fa = pysam.FastaFile(F % h); L = dict(zip(fa.references, fa.lengths))
        for l in open(B.format(31, h)):
            c, s, e = l.split()[:3]; s, e = int(s), int(e)
            if min(s, L[c] - e) < END: cc = c if c in ("chrX", "chrY") else f"{c}_Hap{h[-1]}"; v.append(np.median([dep[cc].get(i, 0) for i in range(s, e)]))
        v = np.array(v); print(p, h, "terminal k-mers", len(v), "median depth", np.median(v), "depth<=1: %.1f%%" % (100 * (v <= 1).mean()), "<=5: %.1f%%" % (100 * (v <= 5).mean()))
