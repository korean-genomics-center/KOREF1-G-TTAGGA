#!/usr/bin/env python3
"""Interior clusters of 31-mers without read support that known_issues_v4 does not cover.
10-kb tiles whose QV (hybrid k-mers, k = 31) is below 40, i.e. >= 31 unsupported 31-mers, after removing k-mers within 3 kb of a
chromosome end or inside the v4 base-level track. Interval = first to last such k-mer of adjacent tiles. -> work/kmer_clusters.hap{1,2}.bed"""
import collections, math, pysam
from pathlib import Path
O = Path(__file__).resolve().parent.parent; A = O.parent
need = next(n for n in range(1, 99) if -10 * math.log10(1 - (1 - n / (10000)) ** (1 / 31)) < 40); print("k-mers per 10 kb for QV<40:", need)
for h, X in ((1, "P"), (2, "M")):
    fa = pysam.FastaFile(f"/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta"); L = dict(zip(fa.references, fa.lengths))
    T = collections.defaultdict(list)
    for p, f in ((A / f"22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/known_issues.hap{h}.called_bases.bed", lambda r: True), (A / f"39_QV_Unsupported_Kmer_Location/results/known_issues_v4.hap{h}.bed", lambda r: r[3].startswith(("low_conf", "terminal")))):
        for l in open(p):
            r = l.split("\t")
            if l[0] != "#" and f(r): T[r[0]].append((int(r[1]), int(r[2])))
    B = collections.defaultdict(list)
    for l in open(A / f"28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.hap{h}_only.bed"):
        c, s, e = l.split()[:3]; s, e = int(s), int(e)
        if min(s, L[c] - e) >= 3000 and not any(a < e and b > s for a, b in T[c]): B[c, s // 10000].append((s, e))
    out = []
    for c, b in sorted(k for k, v in B.items() if len(v) >= need):
        v = B[c, b]; s, e, n = v[0][0], max(x[1] for x in v), len(v)
        if out and out[-1][0] == c and out[-1][4] == b - 1: out[-1][2] = e; out[-1][3] += n; out[-1][4] = b
        else: out.append([c, s, e, n, b])
    key = lambda r: (int(r[0][3:]) if r[0][3:].isdigit() else 99, r[1]); out.sort(key=key)
    with open(O / f"work/kmer_clusters.hap{h}.bed", "w") as f:
        for i, (c, s, e, n, b) in enumerate(out, 1):
            q = fa.fetch(c, s, e).upper(); pur = max(q.count("G") + q.count("A"), q.count("C") + q.count("T")) / len(q); gc = (q.count("G") + q.count("C")) / len(q)
            print(c, s, e, "low_kmer_support", f"KI_{X}_KC{i:02d}", n, f"{pur:.2f}", f"{gc:.2f}", sep="\t", file=f)
    print(h, len(out), "clusters", sum(r[2] - r[1] for r in out), "bp", sum(r[3] for r in out), "k-mers")
