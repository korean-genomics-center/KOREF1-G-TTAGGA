#!/usr/bin/env python3
"""Flank-anchored ONT reads at each assembled rDNA array boundary, from the existing secphase-corrected
diploid ONT BAM (read-only).

For every alignment (primary or supplementary) overlapping boundary +/- 5 kb:
  flank_aln_bp   : reference bp aligned on the unique-flank side of the boundary (anchor requires >= 20 kb)
  into_aln_bp    : reference bp of the SAME alignment that lies inside the array
  clip_beyond_bp : read bases clipped beyond the alignment end on the array side (S/H clips)
  reach_upper_bp : into_aln_bp + clip_beyond_bp (upper bound of how far the read can extend into the array)
A read is 'spanning' if it has >= 20 kb anchors on both sides of the same array (any of its alignments, using SA).
DJ = array start (low coordinate, telomeric side); PJ = array end (centromeric side).
usage: 08_ont_bam_boundary_reads.py <bam> <arrays.diploid_coords.bed> <out_reads.tsv> <out_summary.tsv>
"""
import sys
import re
import pysam

ANCH = 20000
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def clips(cigar_tuples):
    left = right = 0
    if cigar_tuples and cigar_tuples[0][0] in (4, 5):
        left = cigar_tuples[0][1]
    if cigar_tuples and cigar_tuples[-1][0] in (4, 5):
        right = cigar_tuples[-1][1]
    return left, right


def sa_spans(rec):
    """reference spans of all alignments of this read: (chrom, start, end, strand, mapq)."""
    out = [(rec.reference_name, rec.reference_start, rec.reference_end, "-" if rec.is_reverse else "+", rec.mapping_quality)]
    if rec.has_tag("SA"):
        for s in rec.get_tag("SA").strip(";").split(";"):
            c, pos, st, cig, mq, nm = s.split(",")
            rl = sum(int(n) for n, op in CIG.findall(cig) if op in "MDN=X")
            out.append((c, int(pos) - 1, int(pos) - 1 + rl, st, int(mq)))
    return out


def main():
    bam_p, bed, out_reads, out_sum = sys.argv[1:5]
    bam = pysam.AlignmentFile(bam_p)
    arrays = [l.split() for l in open(bed)]
    ro = open(out_reads, "w")
    ro.write("array_id\tside\tread\tread_len\tstrand\tmapq\tis_supp\tflank_aln_bp\tinto_aln_bp\tclip_beyond_bp\treach_upper_bp\tspanning\n")
    so = open(out_sum, "w")
    so.write("array_id\tarray_len_bp\tside\tn_anchored_reads\tn_mapq_ge20\tmax_into_aln_bp\tmedian_into_aln_bp\t"
             "max_reach_upper_bp\tn_reach_upper_ge_array\tn_spanning_reads\tmax_read_len_anchored\n")
    for chrom, s, e, aid in arrays:
        s, e = int(s), int(e)
        alen = e - s
        per_side = {}
        span_reads = set()
        for side, b in (("DJ", s), ("PJ", e)):
            rows = {}
            for rec in bam.fetch(chrom, max(0, b - 5000), b + 5000):
                if rec.is_unmapped or rec.is_secondary:
                    continue
                rs, re_ = rec.reference_start, rec.reference_end
                lc, rc = clips(rec.cigartuples)
                rlen = rec.infer_read_length()
                if side == "DJ":
                    flank = max(0, min(re_, s) - rs)
                    into = max(0, min(re_, e) - max(rs, s))
                    beyond = rc  # clip at the high-coordinate end of the alignment (reference orientation)
                else:
                    flank = max(0, re_ - max(rs, e))
                    into = max(0, min(re_, e) - max(rs, s))
                    beyond = lc  # clip at the low-coordinate end
                if flank < ANCH:
                    continue
                # spanning: any alignment of this read anchors >= 20 kb on the opposite side
                opp = False
                for c, a0, a1, st, mq in sa_spans(rec):
                    if c != chrom:
                        continue
                    if side == "DJ" and (a1 - max(a0, e)) >= ANCH:
                        opp = True
                    if side == "PJ" and (min(a1, s) - a0) >= ANCH:
                        opp = True
                if opp:
                    span_reads.add(rec.query_name)
                key = rec.query_name
                row = (rlen, "-" if rec.is_reverse else "+", rec.mapping_quality, int(rec.is_supplementary),
                       flank, into, beyond, into + beyond, int(opp))
                if key not in rows or row[5] > rows[key][5]:
                    rows[key] = row
            per_side[side] = rows
            for k, r in rows.items():
                ro.write(f"{aid}\t{side}\t{k}\t" + "\t".join(map(str, r)) + "\n")
        for side, rows in per_side.items():
            v = list(rows.values())
            into = sorted(r[5] for r in v)
            reach = [r[7] for r in v]
            so.write(f"{aid}\t{alen}\t{side}\t{len(v)}\t{sum(r[2] >= 20 for r in v)}\t{max(into) if into else 0}\t"
                     f"{into[len(into)//2] if into else 0}\t{max(reach) if reach else 0}\t"
                     f"{sum(x >= alen for x in reach)}\t{len(span_reads)}\t{max((r[0] for r in v), default=0)}\n")


if __name__ == "__main__":
    main()
