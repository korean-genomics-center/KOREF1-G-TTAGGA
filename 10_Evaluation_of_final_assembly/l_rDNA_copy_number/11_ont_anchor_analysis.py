#!/usr/bin/env python3
"""Flank-anchored extension of raw ONT reads into each assembled rDNA array (assembly-independent inside arrays).

Inputs
  unit BAM  : recruited ONT reads aligned to the KY962518 unit -> rDNA intervals on each read (read orientation)
  PAF       : the same reads aligned to the whole diploid assembly (lr:hq) -> flank anchors
Definitions
  anchor    : an assembly alignment on the array's contig with >= MIN_ANCHOR bp of reference outside the array on one
              side that reaches to within 10 kb of (or crosses) that boundary (DJ = array start, PJ = array end)
  extension : (includes up to ~4 kb of diverged rDNA-like sequence that sits immediately distal of every array, plus
              merge gaps; hence "exceeds assembly" is only called at > assembled length + 15 kb)
  extension : length of the rDNA-covered read stretch that starts within 10 kb of the anchor end and continues
              away from the flank (rDNA intervals merged with <= 10 kb gaps); units = extension / 44,838
  spanning  : one read with a DJ anchor and a PJ anchor of the same array on the same strand; the read distance
              between the two anchors is a read-measured array length
usage: 11_ont_anchor_analysis.py <unit.bam> <paf> <arrays.diploid_coords.bed> <outdir> [min_anchor=20000]
"""
import sys
import os
from collections import defaultdict
import pysam

UNIT = 44838
NEAR = 10000
GAP = 10000


def merge(iv, gap):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def main():
    ubam, paf, bed, od = sys.argv[1:5]
    min_anchor = int(sys.argv[5]) if len(sys.argv) > 5 else 20000
    os.makedirs(od, exist_ok=True)
    # rDNA intervals per read, read orientation
    rd = defaultdict(list)
    rlen = {}
    for rec in pysam.AlignmentFile(ubam):
        if rec.is_unmapped or rec.is_secondary:
            continue
        ct = rec.cigartuples
        lead = ct[0][1] if ct[0][0] in (4, 5) else 0
        trail = ct[-1][1] if ct[-1][0] in (4, 5) else 0
        aq = sum(n for op, n in ct if op in (0, 1, 7, 8))
        L = lead + aq + trail
        rlen[rec.query_name] = L
        a, b = lead, lead + aq
        if rec.is_reverse:
            a, b = L - b, L - a
        rd[rec.query_name].append((a, b))
    rdm = {r: merge(v, GAP) for r, v in rd.items()}
    rdna_bp = {r: sum(b - a for a, b in merge(v, 0)) for r, v in rd.items()}
    # read-length distribution of rDNA-containing reads
    with open(f"{od}/ont_rdna_read_length_distribution.tsv", "w") as f:
        f.write("min_rdna_bp_in_read\tn_reads\tn_ge_100kb\tn_ge_200kb\tn_ge_300kb\tn_ge_500kb\tn_ge_1Mb\tmax_read_len\t"
                "N50_read_len\ttotal_rdna_bp\n")
        for thr in (3000, 44838):
            ls = sorted((rlen[r] for r in rdna_bp if rdna_bp[r] >= thr), reverse=True)
            tot = sum(ls)
            acc, n50 = 0, 0
            for x in ls:
                acc += x
                if acc >= tot / 2:
                    n50 = x
                    break
            trd = sum(v for v in rdna_bp.values() if v >= thr)
            f.write(f"{thr}\t{len(ls)}\t" + "\t".join(str(sum(x >= t for x in ls)) for t in (1e5, 2e5, 3e5, 5e5, 1e6))
                    + f"\t{ls[0] if ls else 0}\t{n50}\t{trd}\n")
    # assembly alignments
    aln = defaultdict(list)
    for l in open(paf):
        p = l.split("\t")
        mapq = int(p[11])
        aln[p[0]].append((p[5], int(p[7]), int(p[8]), p[4], int(p[2]), int(p[3]), mapq, int(p[1])))
    arrays = [l.split() for l in open(bed)]
    ro = open(f"{od}/ont_anchor_reads.tsv", "w")
    ro.write("array_id\tside\tread\tread_len\tstrand\tmapq\tanchor_ref_bp\text_rdna_bp\text_units\t"
             "read_bp_beyond_anchor\trdna_bp_in_read\tspanning\tspan_read_distance_bp\n")
    so = open(f"{od}/ont_anchor_summary.tsv", "w")
    so.write("array_id\tassembled_len_bp\tassembled_units\tside\tn_anchored\tn_anchored_mapq20\tmax_ext_bp\t"
             "max_ext_units\tmedian_ext_bp\tn_ext_gt_assembled_len_plus15kb\tn_ext_to_read_end\tn_spanning\t"
             "span_distance_bp_median\tlower_bound_len_bp\tlower_bound_units\n")
    for chrom, s, e, aid in arrays:
        s, e = int(s), int(e)
        A = e - s
        side_rows = {"DJ": [], "PJ": []}
        anchors = defaultdict(dict)
        for r, al in aln.items():
            for c, ts, te, st, qs, qe, mq, ql in al:
                if c != chrom:
                    continue
                sides = []
                if ts <= s - min_anchor and te >= s - NEAR:
                    sides.append(("DJ", min(te, s) - ts, max(0, te - s)))
                if te >= e + min_anchor and ts <= e + NEAR:
                    sides.append(("PJ", te - max(ts, e), max(0, e - ts)))
                for side, ref_out, over in sides:
                    # read direction pointing into the array; 'start' = read position at the array boundary
                    into_fwd = (side == "DJ") == (st == "+")
                    if side == "DJ":
                        start = qe - over if st == "+" else qs + over
                    else:
                        start = qs + over if st == "+" else qe - over
                    ivs = rdm.get(r, [])
                    ext = 0
                    if into_fwd:
                        for a, b in ivs:
                            if b > start and a <= start + NEAR:
                                ext = b - max(a, start)
                                break
                        beyond = ql - start
                    else:
                        for a, b in reversed(ivs):
                            if a < start and b >= start - NEAR:
                                ext = min(b, start) - a
                                break
                        beyond = start
                    prev = anchors[side].get(r)
                    if prev is None or ref_out > prev["ref_out"]:
                        anchors[side][r] = dict(ref_out=ref_out, st=st, mq=mq, ql=ql, ext=ext, beyond=beyond,
                                                qb=start)
        span = {}
        for r in set(anchors["DJ"]) & set(anchors["PJ"]):
            d, p = anchors["DJ"][r], anchors["PJ"][r]
            if d["st"] != p["st"]:
                continue
            dist = (p["qb"] - d["qb"]) if d["st"] == "+" else (d["qb"] - p["qb"])
            if dist > 0:
                span[r] = dist
        for side in ("DJ", "PJ"):
            for r, a in anchors[side].items():
                ro.write(f"{aid}\t{side}\t{r}\t{a['ql']}\t{a['st']}\t{a['mq']}\t{a['ref_out']}\t{a['ext']}\t"
                         f"{a['ext']/UNIT:.2f}\t{a['beyond']}\t{rdna_bp.get(r,0)}\t{int(r in span)}\t{span.get(r,'')}\n")
        sd = sorted(span.values())
        # conservative per-array lower bound: longest single-side extension (sides may overlap), or the
        # longest read-measured flank-to-flank distance when spanning reads exist
        lb = max([x["ext"] for side in ("DJ", "PJ") for x in anchors[side].values()] + [0])
        if sd:
            lb = sd[len(sd) // 2]  # read-measured flank-to-flank length (median of spanning reads)
        for side in ("DJ", "PJ"):
            v = list(anchors[side].values())
            ex = sorted(x["ext"] for x in v)
            to_end = sum(1 for x in v if x["ext"] > 0 and x["beyond"] - x["ext"] < NEAR)
            mx = ex[-1] if ex else 0
            so.write(f"{aid}\t{A}\t{A/UNIT:.2f}\t{side}\t{len(v)}\t{sum(x['mq'] >= 20 for x in v)}\t{mx}\t{mx/UNIT:.2f}\t"
                     f"{ex[len(ex)//2] if ex else 0}\t{sum(x >= A + 15000 for x in ex)}\t{to_end}\t{len(span)}\t"
                     f"{sd[len(sd)//2] if sd else ''}\t{lb}\t{lb/UNIT:.2f}\n")


if __name__ == "__main__":
    main()
