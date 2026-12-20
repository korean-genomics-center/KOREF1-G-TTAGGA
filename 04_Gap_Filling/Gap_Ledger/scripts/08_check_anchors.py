#!/usr/bin/env python3
"""08_check_anchors.py - check the gap-closed intervals of 07: the 200 bp just outside each interval in the
gap-closed FASTA must equal the gap-side 200 bp of the flank taken next to the N-run when the gap was first seen
(R1 / R3 / R8 output). A mismatch means the contig end was trimmed by TGS-GapCloser (anchor moved) or a later round
changed it. Output: work/anchor_check.tsv"""
import csv, os
from pathlib import Path
L = str(Path(__file__).resolve().parents[1])
N = 200
paths = {}
for line in os.popen(f"bash -c 'source {L}/scripts/00_config.sh; fasta_list'"):
    h, lab, p = line.rstrip("\n").split("\t"); paths[(h, lab)] = p
fl = {}
name = None
for l in open(f"{L}/work/flanks/flanks.fa"):
    if l.startswith(">"):
        name = l[1:].strip()
    elif name.endswith("|10000"):
        fl[name.rsplit("|", 1)[0]] = l.strip()
iv = list(csv.DictReader(open(f"{L}/work/gapclosed_intervals.tsv"), delimiter="\t"))
want = {}
for r in iv:
    want.setdefault(r["hap"], set()).add(r["chrom"])
seqs = {}
for h, chroms in want.items():
    name, buf = None, []
    with open(paths[(h, "gapclosed")], "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name in chroms: seqs[(h, name)] = b"".join(buf).decode()
                name = line[1:].split()[0].decode(); buf = []
            elif name in chroms:
                buf.append(line.rstrip(b"\r\n").upper())
        if name in chroms: seqs[(h, name)] = b"".join(buf).decode()
with open(f"{L}/work/anchor_check.tsv", "w") as fo:
    fo.write("gap_id\tleft_anchor_match\tright_anchor_match\n")
    for r in iv:
        s = seqs[(r["hap"], r["chrom"])]; a, b = int(r["gc_start0"]), int(r["gc_end"])
        lf, rf = fl.get(r["gap_id"] + "|L"), fl.get(r["gap_id"] + "|R")
        lm = "na" if (lf is None or a == 0) else str(s[a - N:a] == lf[-N:])
        if lm == "False":   # joined by overlap: TGS keeps the right contig and trims the left one by the overlap
            k = next((k for k in range(1, 5001) if s[a - N:a] == lf[-N - k:-k]), None)
            if k:
                lm = f"True(left contig trimmed by {k} bp)"
        rm = "na" if (rf is None or b >= len(s)) else str(s[b:b + N] == rf[:N])
        fo.write(f"{r['gap_id']}\t{lm}\t{rm}\n")
print(open(f"{L}/work/anchor_check.tsv").read())
