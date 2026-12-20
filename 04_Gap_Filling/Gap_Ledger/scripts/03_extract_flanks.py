#!/usr/bin/env python3
"""03_extract_flanks.py - write the left/right flanks (default 10 kb) of every gap ever present.

Flank source: the FASTA of the step in which the gap is first seen after manual edits
  original gaps            -> R1 output (pre-scaffold with the R1 contig-end trims applied; the flanking contig ends
                              are what later rounds joined)
  R1 placeholders          -> R1 output
  R3 donor N-runs          -> R3 output
  R8 placeholders          -> R8 output (manual scaffolding FASTA)
Flanks stop at the neighbouring N-run or the sequence end. Output: work/flanks/flanks.fa, work/flanks/flanks.tsv
usage: 03_extract_flanks.py [comma-separated flank sizes, default 10000,50000,200000]
Records are named <gap_id>|L|<size> and <gap_id>|R|<size>; flanks.tsv lists the 10-kb flank coordinates.
"""
import sys, os, csv
from pathlib import Path
from collections import defaultdict

L = str(Path(__file__).resolve().parents[1])
SIZES = [int(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "10000,50000,200000").split(",")]
FL = SIZES[0]
OUT = f"{L}/work/flanks"
os.makedirs(OUT, exist_ok=True)

paths = {}
for line in os.popen(f"bash -c 'source {L}/scripts/00_config.sh; fasta_list'"):
    h, lab, p = line.rstrip("\n").split("\t")
    paths[(h, lab)] = p

gaps = {r["gap_id"]: r for r in csv.DictReader(open(f"{L}/work/gaps_tracked.tsv"), delimiter="\t")}
pos = defaultdict(dict)
for r in csv.DictReader(open(f"{L}/work/gap_positions_by_step.tsv"), delimiter="\t"):
    pos[r["gap_id"]][r["step"]] = (r["chrom"], int(r["start0"]), int(r["end"]))


def src_step(g):
    o = g["origin"]
    if o == "pre" or o == "R1_placeholder":
        return "R1"
    return o.split("_")[0]          # R3 / R8


want = defaultdict(list)  # (hap, step) -> [(gid, chrom, s, e)]
for gid, g in gaps.items():
    st = src_step(g)
    c, s, e = pos[gid][st]
    want[(g["hap"], st)].append((gid, c, s, e))

nruns = {}
for (h, st) in want:
    d = defaultdict(list)
    for l in open(f"{L}/work/nscan/{h}.{st}.nruns.bed"):
        c, s, e, n = l.split(); d[c].append((int(s), int(e)))
    nruns[(h, st)] = d

fa = open(f"{OUT}/flanks.fa", "w")
tsv = open(f"{OUT}/flanks.tsv", "w")
tsv.write("gap_id\thap\tsource_step\tchrom\tgap_start0\tgap_end\tchrom_len\tleft_start0\tleft_end\tright_start0\tright_end\n")
for (h, st), items in sorted(want.items()):
    byc = defaultdict(list)
    for it in items:
        byc[it[1]].append(it)
    name, buf = None, []

    def handle(name, seq):
        for gid, c, s, e in byc.get(name, []):
            runs = nruns[(h, st)][c]
            prev_end = max([re for rs, re in runs if re <= s], default=0)
            next_start = min([rs for rs, re in runs if rs >= e], default=len(seq))
            ls, le = max(prev_end, s - FL), s
            rs_, re_ = e, min(next_start, e + FL)
            tsv.write(f"{gid}\t{h}\t{st}\t{c}\t{s}\t{e}\t{len(seq)}\t{ls}\t{le}\t{rs_}\t{re_}\n")
            for sz in SIZES:
                a, b = max(prev_end, s - sz), s
                if b - a >= 500 and (sz == FL or b - a > FL):
                    fa.write(f">{gid}|L|{sz}\n{seq[a:b].decode()}\n")
                a, b = e, min(next_start, e + sz)
                if b - a >= 500 and (sz == FL or b - a > FL):
                    fa.write(f">{gid}|R|{sz}\n{seq[a:b].decode()}\n")
    with open(paths[(h, st)], "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name in byc:
                    handle(name, b"".join(buf).upper())
                name = line[1:].split()[0].decode(); buf = []
            elif name in byc:
                buf.append(line.rstrip(b"\r\n"))
        if name in byc:
            handle(name, b"".join(buf).upper())
fa.close(); tsv.close()
print("done", sum(len(v) for v in want.values()), "gaps")
