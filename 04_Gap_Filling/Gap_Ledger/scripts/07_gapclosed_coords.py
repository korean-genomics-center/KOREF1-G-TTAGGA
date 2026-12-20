#!/usr/bin/env python3
"""07_gapclosed_coords.py - exact position of every gap's filled interval in the gap-closed FASTA (= R9 output).

Each gap is a span [a, b) whose left anchor (base a-1, last retained base of the left contig) and right anchor
(base b, first retained base of the right contig) are carried through every later step:
  TGS-GapCloser rounds: through the S segments of <prefix>.gap_fill_detail (in -> out coordinates). An anchor that
    TGS trimmed away is moved to the nearest retained base (end of the previous / start of the next S segment), so
    trimmed contig ends count as part of the new sequence.
  manual scaffolding (R8): identity before the edited junction, shifted by the change in chromosome length after it.
Start spans: original gaps and R1 placeholders = their N-run in the R1 output; terminal gaps = chromosome end to the
draft-side anchor (hap1 chr13 p-end [0, b); hap2 chr15 q-end [a, chrom end)); donor N-runs and R8 placeholders =
their N-run in the output of the round that created them. A contig-chained gap therefore ends up spanning the whole
inserted chain. Output: work/gapclosed_intervals.tsv
"""
import csv, glob, importlib.util, json, sys
from pathlib import Path
from collections import defaultdict

L = str(Path(__file__).resolve().parents[1])
spec = importlib.util.spec_from_file_location("trk", f"{L}/scripts/02_track_gaps.py")
trk = importlib.util.module_from_spec(spec); spec.loader.exec_module(trk)


def read_len(tag):
    return {l.split()[0]: int(l.split()[1]) for l in open(f"{L}/work/nscan/{tag}.len.tsv")}


def read_segments(d):
    pre = glob.glob(f"{d}/*.gap_fill_detail")[0]
    seg = defaultdict(list); cur = None
    for l in open(pre):
        p = l.split()
        if not p:
            continue
        if p[0].startswith(">"):
            cur = p[0][1:]; continue
        if p[2] == "S":
            seg[cur].append((int(p[3]) - 1, int(p[4]), int(p[0]) - 1, int(p[1])))  # in_s0, in_e, out_s0, out_e
    return seg


def map_left(segs, x):     # x = 0-based position of the left anchor base
    for i0, i1, o0, o1 in segs:
        if i0 <= x < i1:
            return x - i0 + o0
    prev = [s for s in segs if s[1] <= x]
    return prev[-1][3] - 1 if prev else 0


def map_right(segs, x):    # x = 0-based position of the right anchor base
    for i0, i1, o0, o1 in segs:
        if i0 <= x < i1:
            return x - i0 + o0
    nxt = [s for s in segs if s[0] >= x]
    return nxt[0][2] if nxt else None


gaps = {r["gap_id"]: r for r in csv.DictReader(open(f"{L}/work/gaps_tracked.tsv"), delimiter="\t")}
pos = defaultdict(dict)
for r in csv.DictReader(open(f"{L}/work/gap_positions_by_step.tsv"), delimiter="\t"):
    pos[r["gap_id"]][r["step"]] = (int(r["start0"]), int(r["end"]))

out = []
for hap, steps in trk.LINEAGE.items():
    span = {}      # gid -> [a, b, term]   (term: 'p' left fixed at 0, 'q' right fixed at chrom end)
    order = [s[0] for s in steps]
    lens = {"R1": read_len(f"{hap}.R1")}
    for gid, g in gaps.items():
        if g["hap"] != hap:
            continue
        if g["origin"] in ("pre", "R1_placeholder"):
            s, e = pos[gid]["R1"]
            if g["position"] == "p-terminal":
                span[gid] = [0, e, "p"]
            elif g["position"] == "q-terminal":
                span[gid] = [s, lens["R1"][g["chrom"]], "q"]
            else:
                span[gid] = [s, e, ""]
    prev = "R1"
    for rnd, kind, path in steps[1:]:
        lens[rnd] = read_len(f"{hap}.{rnd}")
        if kind == "tgs":
            seg = read_segments(path)
            for gid, sp in span.items():
                c = gaps[gid]["chrom"]
                a = 0 if sp[2] == "p" else map_left(seg[c], sp[0] - 1) + 1
                b = lens[rnd][c] if sp[2] == "q" else map_right(seg[c], sp[1])
                sp[0], sp[1] = a, b
        else:
            cfg = json.load(open(path))["manual_scaffolding"]
            prev_n = defaultdict(list)
            for l in open(f"{L}/work/nscan/{hap}.{prev}.nruns.bed"):
                cc, s, e, n = l.split(); prev_n[cc].append((int(s), int(e)))
            for gid, sp in span.items():
                c = gaps[gid]["chrom"]
                if c not in cfg:
                    continue
                assert len(prev_n[c]) == 1 and all(not el.get("range") for el in cfg[c] if el["source"] == "assembly")
                gs, ge = prev_n[c][0]
                shift = lens[rnd][c] - lens[prev][c]
                a = sp[0] if sp[0] <= gs else sp[0] + shift
                b = sp[1] if sp[1] <= gs else sp[1] + shift
                sp[0], sp[1] = a, b
        # gaps that open in this step
        for gid, g in gaps.items():
            if g["hap"] == hap and g["created_in"] == rnd:
                s, e = pos[gid][rnd]
                span[gid] = [s, e, ""]
        prev = rnd
    for gid, (a, b, t) in span.items():
        out.append(dict(gap_id=gid, hap=hap, chrom=gaps[gid]["chrom"], gc_start0=a, gc_end=b, gc_len=b - a))

with open(f"{L}/work/gapclosed_intervals.tsv", "w") as fh:
    fh.write("gap_id\thap\tchrom\tgc_start0\tgc_end\tgc_len\n")
    for r in out:
        fh.write("\t".join(str(v) for v in r.values()) + "\n")
print(len(out), "intervals")
