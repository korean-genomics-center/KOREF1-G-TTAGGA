#!/usr/bin/env python3
"""
03_korefs1_ngaps.py — enumerate runs of N (assembly gaps) in a KOREF-S1 v2.1 FASTA.

Usage: python3 03_korefs1_ngaps.py <fasta> <label> <out_dir>
Writes:
  <out_dir>/korefs1_v2.1_<label>.ngaps.bed   (seq, start0, end, length; every N-run >= 1 bp)
  <out_dir>/korefs1_v2.1_<label>.seqsummary.tsv (per sequence: length, n_gaps, gap_bp, N_total)
"""
import os
import re
import sys

fasta, label, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out_dir, exist_ok=True)
pat = re.compile(r"[Nn]+")
bed = open(os.path.join(out_dir, f"korefs1_v2.1_{label}.ngaps.bed"), "w")
summ = open(os.path.join(out_dir, f"korefs1_v2.1_{label}.seqsummary.tsv"), "w")
summ.write("seq\tlength\tn_gaps\tgap_bp\n")


def flush(name, chunks):
    if name is None:
        return
    seq = "".join(chunks)
    n = bp = 0
    for m in pat.finditer(seq):
        s, e = m.start(), m.end()
        bed.write(f"{name}\t{s}\t{e}\t{e - s}\n")
        n += 1
        bp += e - s
    summ.write(f"{name}\t{len(seq)}\t{n}\t{bp}\n")


name, chunks = None, []
with open(fasta) as fh:
    for line in fh:
        if line.startswith(">"):
            flush(name, chunks)
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.rstrip("\n"))
flush(name, chunks)
bed.close()
summ.close()
print(f"done {label}")
