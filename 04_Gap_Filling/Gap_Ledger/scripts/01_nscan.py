#!/usr/bin/env python3
"""N-run scanner. usage: 01_nscan.py <fasta> <out_prefix>
Writes <out_prefix>.len.tsv (seq, length) and <out_prefix>.nruns.bed (seq, start0, end, length).
Reads line by line; works for single-line and wrapped FASTA. Any N/n counts."""
import sys, re
fa, out = sys.argv[1], sys.argv[2]
pat = re.compile(rb"[Nn]+")
fl = open(out + ".len.tsv", "w"); fb = open(out + ".nruns.bed", "w")
def flush(name, chunks):
    if name is None: return
    s = b"".join(chunks)
    fl.write(f"{name}\t{len(s)}\n")
    for m in pat.finditer(s):
        fb.write(f"{name}\t{m.start()}\t{m.end()}\t{m.end()-m.start()}\n")
name, chunks = None, []
with open(fa, "rb") as fh:
    for line in fh:
        if line.startswith(b">"):
            flush(name, chunks)
            name = line[1:].split()[0].decode(); chunks = []
        else:
            chunks.append(line.rstrip(b"\r\n"))
flush(name, chunks)
fl.close(); fb.close()
open(out + ".done", "w").write("ok\n")
