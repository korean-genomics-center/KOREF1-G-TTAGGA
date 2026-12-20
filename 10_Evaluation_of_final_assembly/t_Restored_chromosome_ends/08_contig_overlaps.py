#!/usr/bin/env python3
"""chr13p: overlap between neighbouring local contigs BEFORE they were trimmed for placement, and between the bridging contig and the draft.
Usage: 08_contig_overlaps.py <FASTA with all contigs of the local assembly (p_ctg)> ; writes results/chr13p_contig_overlaps.tsv"""
import re, subprocess, sys, tempfile
from pathlib import Path
A = Path(__file__).resolve().parent.parent; MM = "/path/to/KOREF/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2"
USE = [("ptg000021l", "+", 1, 466869), ("ptg000001l", "+", 12646, 1284701), ("ptg000049l", "-", 925, 864712), ("ptg000063l", "-", 331, 129544), ("ptg000081l", "+", 16854, 24904), ("ptg000068c", "+", 8660, 44980)]
Q = {}; n = None
for l in open(sys.argv[1]):
    if l[0] == ">": n = l[1:].split()[0]; Q[n] = []
    else: Q[n].append(l.strip().upper())
Q = {k: "".join(v) for k, v in Q.items()}; rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
def ori(c, s, a, b):
    """oriented contig, first and last base used (0-based, half-open)"""
    L = len(Q[c]); return (Q[c], a - 1, b) if s == "+" else (rc(Q[c]), L - b, L - a + 1)
def aln(t, q):
    with tempfile.TemporaryDirectory() as d:
        Path(d, "t.fa").write_text(">t\n" + t + "\n"); Path(d, "q.fa").write_text(">q\n" + q + "\n")
        o = subprocess.run([MM, "-cx", "asm20", "--eqx", "-N", "20", "-p", "0.1", "-t", "16", d + "/t.fa", d + "/q.fa"], capture_output=True, text=True, check=True).stdout
    return [(int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[9]), int(f[10]), int(next(x for x in f if x.startswith("NM:i:"))[5:])) for f in (l.split("\t") for l in o.splitlines())]
out = ["join\tleft_contig\tright_contig\tright_contig_trimmed_at_start_bp\tleft_contig_trimmed_at_end_bp\toverlap_bp\tidentity_pct\tleft_interval_of_overlap\tright_interval_of_overlap"]
for i in range(5):
    l, la, lb = ori(*USE[i]); r, ra, rb = ori(*USE[i + 1]); H = [h for h in aln(l, r) if h[2] == "+" and h[3] < lb + 2000 and h[4] > lb - 3000 and h[0] < ra + 3000 and h[1] > ra - 3000]      # the alignment that contains the cut points of both contigs
    print(i + 1, i + 2, "cut left", lb, "of", len(l), "| cut right", ra, "|", [(h, f"{100 * h[5] / h[6]:.3f}") for h in H] or aln(l, r)[:6])
    if H: h = max(H, key=lambda h: h[5]); out.append(f"{i+1}|{i+2}\t{USE[i][0]}\t{USE[i+1][0]}\t{ra}\t{len(l)-lb}\t{h[4]-h[3]}\t{100*h[5]/h[6]:.3f}\t{h[3]}-{h[4]}\t{h[0]}-{h[1]}")
d = "".join(x.strip() for x in open(A / "work/draft.chr13.fa") if x[0] != ">").upper()      # contig 6 is one circular rDNA unit; the draft begins inside the same array
h = min((h for h in aln(d[130:60000], Q["ptg000068c"]) if h[2] == "+" and h[6] > 5000), key=lambda h: h[3]); out.append(f"6|draft\tptg000068c\tdraft chr13\t0\t0\t{h[4]-h[3]}\t{100*h[5]/h[6]:.3f}\t{h[0]}-{h[1]}\t{h[3]+130}-{h[4]+130}")
(A / "results/chr13p_contig_overlaps.tsv").write_text("\n".join(out) + "\n"); print("\n".join(out))
