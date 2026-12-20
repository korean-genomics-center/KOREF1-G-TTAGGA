#!/usr/bin/env python3
"""What QV does not show: unsupported 31-mers (hybrid Illumina+HiFi, each >1x; analysis 28) inside the called bases of the 157 concordant loci
(analysis 22), and the number of unsupported 31-mers and erroneous bases that a QV stands for in a 3-Gb haplotype (Merqury definition).
Output: results/qv_vs_structure.tsv, results/qv_absolute.tsv"""
import collections, math
from pathlib import Path
O = Path(__file__).resolve().parent.parent; A = O.parent; n = collections.Counter(); bp = collections.Counter(); R = []
for h in ("hap1", "hap2"):
    iv = collections.defaultdict(list)
    for l in open(A / f"22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/known_issues.{h}.called_bases.bed"):
        if l.startswith("#"): continue
        c, s, e, i = l.split("\t")[:4]; i = i.strip(); iv[c].append((int(s), int(e), i)); bp[i] += int(e) - int(s); n[i] += 0
    for l in open(A / f"28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.{h}_only.bed"):
        c, s, e = l.split()[:3]
        for i in {i for a, b, i in iv[c] if a < int(e) and b > int(s)}: n[i] += 1
with open(O / "results/qv_vs_structure.tsv", "w") as f:
    f.write("locus\tcalled_bp\tunsupported_31mers\n"); [f.write(f"{i}\t{bp[i]}\t{n[i]}\n") for i in sorted(n)]
z = [i for i in n if not n[i]]; t = sum(bp.values()); print(len(n), "loci", t, "bp; without unsupported 31-mer:", len(z), "loci", sum(bp[i] for i in z), "bp", f"{100*sum(bp[i] for i in z)/t:.1f}%"); print("KI_P_076 (PAR1 junction):", n["KI_P_076"])
with open(O / "results/qv_absolute.tsv", "w") as f:
    f.write("QV\terroneous_bases_per_3Gb\tunsupported_31mers_per_3Gb\n")
    for q in range(40, 90, 10): p = 10 ** (-q / 10); r = f"{q}\t{3e9*p:.0f}\t{3e9*(1-(1-p)**31):.0f}"; print(r); f.write(r + "\n")
