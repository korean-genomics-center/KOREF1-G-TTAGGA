#!/usr/bin/env python3
"""GC fraction (of ACGT) per sequence for a FASTA. Usage: 15_chrom_gc.py <fasta> <label> >> out.tsv"""
import sys
f, lab = sys.argv[1], sys.argv[2]
def emit(name, seq):
    s = b''.join(seq).upper(); gc = s.count(b'G') + s.count(b'C'); at = s.count(b'A') + s.count(b'T')
    print(f'{lab}\t{name}\t{len(s)}\t{gc/(gc+at):.5f}' if gc + at else f'{lab}\t{name}\t{len(s)}\tNA', flush=True)
name, seq = None, []
with open(f, 'rb') as fh:
    for l in fh:
        if l.startswith(b'>'):
            if name: emit(name, seq)
            name, seq = l[1:].split()[0].decode(), []
        else: seq.append(l.strip())
if name: emit(name, seq)
