#!/usr/bin/env python3
"""Count assembled 45S units per array from arrays_vs_unit.paf (query = array, target = KY962518 unit).

Consecutive alignment blocks are merged into one unit copy while the unit coordinate keeps advancing
(in the block's strand direction); a new copy starts when the unit coordinate wraps around.
full unit   : merged unit-coordinate coverage >= 90% of 44,838 bp
coding unit : covers the whole 18S-5.8S-28S region (KY962518 3,658-12,971) with >= 95% coverage
usage: 07_assembled_units.py <arrays.fa.fai> <arrays_vs_unit.paf> <arrays_tsv> <out_units.tsv> <out_per_array.tsv>
"""
import sys
from collections import defaultdict

UNIT = 44838
COD_S, COD_E = 3657, 12971  # 0-based half-open of 18S..28S


def cov_len(iv, lo=0, hi=UNIT):
    iv = sorted((max(a, lo), min(b, hi)) for a, b in iv if min(b, hi) > max(a, lo))
    tot, cs, ce = 0, None, None
    for a, b in iv:
        if cs is None or a > ce:
            if cs is not None:
                tot += ce - cs
            cs, ce = a, b
        else:
            ce = max(ce, b)
    if cs is not None:
        tot += ce - cs
    return tot


def main():
    fai, paf, arrays_tsv, out_units, out_arr = sys.argv[1:6]
    alen = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
    hits = defaultdict(list)
    for l in open(paf):
        p = l.split("\t")
        # qstart, qend, strand, tstart, tend, matches, alnlen
        hits[p[0]].append((int(p[2]), int(p[3]), p[4], int(p[7]), int(p[8]), int(p[9]), int(p[10])))
    meta = {}
    for l in list(open(arrays_tsv))[1:]:
        p = l.rstrip("\n").split("\t")
        meta[p[0]] = p
    uo = open(out_units, "w")
    uo.write("array_id\tunit_idx\tq_start\tq_end\tstrand\tunit_cov_bp\tunit_cov_frac\tcoding_cov_frac\tidentity\tclass\n")
    ao = open(out_arr, "w")
    ao.write("array_id\thap\tchrom\tstart\tend\tarray_len_bp\tstrand_major\tn_full_units\tn_partial_units\t"
             "n_coding_units\tunit_equiv_bp_over_44838\trdna_aligned_bp\tunit_equiv_aligned_over_44838\n")
    for aid in meta:
        hs = sorted(hits.get(aid, []))
        units, cur, last_t = [], None, None
        for h in hs:
            qs, qe, st, ts, te, m, al = h
            pos = ts if st == "+" else UNIT - te  # unit coordinate in read direction
            new = cur is None or st != cur["strand"] or pos < last_t - 2000
            if new:
                cur = {"strand": st, "qs": qs, "qe": qe, "iv": [], "m": 0, "al": 0}
                units.append(cur)
            cur["qe"] = qe
            cur["iv"].append((ts, te))
            cur["m"] += m
            cur["al"] += al
            last_t = (te if st == "+" else UNIT - ts)
        nf = npar = ncod = 0
        strands = defaultdict(int)
        aligned = 0
        for i, u in enumerate(units):
            c = cov_len(u["iv"])
            cc = cov_len(u["iv"], COD_S, COD_E) / (COD_E - COD_S)
            cls = "full" if c >= 0.9 * UNIT else "partial"
            nf += cls == "full"
            npar += cls == "partial"
            ncod += cc >= 0.95
            strands[u["strand"]] += u["qe"] - u["qs"]
            aligned += c
            uo.write(f"{aid}\t{i+1}\t{u['qs']}\t{u['qe']}\t{u['strand']}\t{c}\t{c/UNIT:.3f}\t{cc:.3f}\t"
                     f"{u['m']/max(u['al'],1):.4f}\t{cls}\n")
        p = meta[aid]
        smaj = max(strands, key=strands.get) if strands else "."
        ao.write(f"{aid}\t{p[1]}\t{p[2]}\t{p[3]}\t{p[4]}\t{alen[aid]}\t{smaj}\t{nf}\t{npar}\t{ncod}\t"
                 f"{alen[aid]/UNIT:.2f}\t{aligned}\t{aligned/UNIT:.2f}\n")


if __name__ == "__main__":
    main()
