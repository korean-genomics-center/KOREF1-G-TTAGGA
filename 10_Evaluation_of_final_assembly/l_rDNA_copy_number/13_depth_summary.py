#!/usr/bin/env python3
"""Summarise read depth across assembled rDNA arrays relative to the genome baseline.

baseline (haploid depth) = median mean-depth of 3,000 random 10 kb autosomal windows of the diploid assembly
array depth ratio        = array mean depth / baseline   (1.0 = depth expected for a correctly sized single-copy array;
                           >1 = more reads than the assembled array accounts for, i.e. collapsed / truncated copies)
usage: 13_depth_summary.py <depth_dir> <assembled_units_per_array.tsv> <out_per_array.tsv> <out_windows.tsv>
"""
import sys
import statistics as st


def load_bedcov(p, has_name=True):
    out = []
    for l in open(p):
        x = l.rstrip("\n").split("\t")
        c, s, e = x[0], int(x[1]), int(x[2])
        name = x[3]
        dsum, nreads = float(x[-2]), int(x[-1])
        out.append((c, s, e, name, dsum / max(e - s, 1), nreads))
    return out


def main():
    dd, units_tsv, out_arr, out_win = sys.argv[1:5]
    units = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in list(open(units_tsv))[1:]}
    res = {}
    wins = {}
    for t in ("hifi", "ont"):
        for q in (0, 1):
            try:
                rnd = load_bedcov(f"{dd}/{t}.random_windows.q{q}.bedcov.tsv")
                arr = load_bedcov(f"{dd}/{t}.arrays.q{q}.bedcov.tsv")
                win = load_bedcov(f"{dd}/{t}.windows.q{q}.bedcov.tsv")
            except FileNotFoundError:
                continue
            base = st.median(r[4] for r in rnd)
            res[(t, q)] = (base, {a[3]: a[4] for a in arr})
            wins[(t, q)] = (base, win)
    ao = open(out_arr, "w")
    cols = ["array_id", "hap", "chrom", "array_len_bp", "assembled_full_units", "assembled_coding_units"]
    for (t, q) in sorted(res):
        cols += [f"{t}_q{q}_baseline", f"{t}_q{q}_array_mean_depth", f"{t}_q{q}_depth_ratio",
                 f"{t}_q{q}_implied_units"]
    ao.write("\t".join(cols) + "\n")
    for aid, u in units.items():
        row = [aid, u[1], u[2], u[5], u[7], u[9]]
        for (t, q) in sorted(res):
            base, arr = res[(t, q)]
            d = arr.get(aid, float("nan"))
            row += [f"{base:.2f}", f"{d:.2f}", f"{d/base:.2f}", f"{d/base*int(u[9]):.1f}"]
        ao.write("\t".join(map(str, row)) + "\n")
    # totals
    for (t, q) in sorted(res):
        base, arr = res[(t, q)]
        tot_bp = sum(int(units[a][5]) for a in units)
        tot_reads_bp = sum(arr[a] * int(units[a][5]) for a in units)
        print(f"{t}\tq{q}\tbaseline={base:.2f}\tall-array depth ratio={tot_reads_bp/tot_bp/base:.2f}\t"
              f"implied total units={tot_reads_bp/base/44838:.1f}")
    wo = open(out_win, "w")
    wo.write("dataset\tcontig\tstart\tend\tarray_id\tmean_depth\tdepth_ratio\n")
    for (t, q), (base, win) in sorted(wins.items()):
        for c, s, e, name, d, n in win:
            wo.write(f"{t}_q{q}\t{c}\t{s}\t{e}\t{name}\t{d:.2f}\t{d/base:.3f}\n")


if __name__ == "__main__":
    main()
