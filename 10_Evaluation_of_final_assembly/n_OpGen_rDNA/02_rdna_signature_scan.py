#!/usr/bin/env python3
"""Alignment-free screen of OpGen SpeI molecules for the 45S rDNA fragment signature.

In-silico SpeI (A^CTAGT) digest of KY962518.1 (44,838 bp) gives 2 sites per unit
(positions 5,059 and 36,528) -> a repeating pair of fragments, 13.4 kb + 31.5 kb.
In the 11 assembled KOREF1 arrays the 13.4-13.5 kb fragment is invariant and the
IGS-containing fragment varies 26-38 kb.  A molecule fragment run is called rDNA when
fragments alternate S (12.0-15.0 kb) and L (22-40 kb) classes; inside a run a single
fragment of 39-52 kb (one missed SpeI site) is tolerated as one unit.

A run must contain >= --min-units units (S+L pairs; a merged unit counts as 1).

Outputs (work/signature/):
  molecule_rdna_runs.tsv   one row per molecule with a run: run start/end (bp in molecule),
                           units, non-rDNA bp/fragments on left and right
  signature_summary.json   counts, plus false-positive calibration on the in-silico
                           diploid map outside the arrays and on fragment-shuffled molecules
"""
from __future__ import annotations

import argparse
import csv
import json
import random
from pathlib import Path

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
ARRAYS = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv")

S_LO, S_HI = 12_000, 15_000
L_LO, L_HI = 22_000, 40_000
M_LO, M_HI = 39_000, 52_000   # unit with one missed site (13.4 + 26..38)


def frag_class(f):
    if S_LO <= f <= S_HI:
        return "S"
    if L_LO <= f <= L_HI:
        return "L"
    if M_LO <= f <= M_HI:
        return "M"
    return "N"


def find_runs(frags, min_units):
    """Return list of (i0, i1_inclusive, units) of alternating S/L runs (M tolerated inside)."""
    cls = [frag_class(f) for f in frags]
    runs = []
    n = len(frags)
    i = 0
    while i < n:
        if cls[i] not in ("S", "L"):
            i += 1
            continue
        j = i
        prev = cls[i]
        s_count = 1 if prev == "S" else 0
        units_m = 0
        while j + 1 < n:
            c = cls[j + 1]
            if (prev == "S" and c == "L") or (prev == "L" and c == "S"):
                prev = c
                s_count += c == "S"
                j += 1
            elif c == "M" and j + 2 < n and cls[j + 2] in ("S", "L"):
                # missed site: merged unit; next fragment must continue the alternation
                units_m += 1
                prev = "L" if cls[j + 2] == "S" else "S"
                j += 1
            else:
                break
        nfr = j - i + 1
        units = (nfr - units_m) // 2 + units_m
        if units >= min_units and s_count >= 2:
            runs.append((i, j, units))
        i = j + 1
    return runs


def read_maps(path):
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            yield p[0], int(p[1]), [int(x) for x in p[3:]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--molecules", default=str(D / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps"))
    ap.add_argument("--refmap", default=str(D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps"))
    ap.add_argument("--min-units", type=int, default=2)
    ap.add_argument("--outdir", default=str(D / "work/signature"))
    ap.add_argument("--shuffle-n", type=int, default=200000, help="molecules shuffled for FP calibration")
    args = ap.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    # 1) calibration on the reference: runs inside vs outside the arrays
    arrays = list(csv.DictReader(open(ARRAYS), delimiter="\t"))
    arr_by_contig = {}
    for a in arrays:
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        arr_by_contig.setdefault(c, []).append((int(a["start"]), int(a["end"]), a["array_id"]))
    ref_runs_in, ref_runs_out = [], []
    for name, ln, frags in read_maps(args.refmap):
        cum = [0]
        for f in frags:
            cum.append(cum[-1] + f)
        for i0, i1, units in find_runs(frags, args.min_units):
            s, e = cum[i0], cum[i1 + 1]
            hit = [aid for (a0, a1, aid) in arr_by_contig.get(name, []) if s < a1 and e > a0]
            rec = {"contig": name, "start": s, "end": e, "units": units, "array": ",".join(hit)}
            (ref_runs_in if hit else ref_runs_out).append(rec)
    with open(out / "refmap_rdna_runs.tsv", "w") as oh:
        w = csv.DictWriter(oh, fieldnames=["contig", "start", "end", "units", "array"], delimiter="\t")
        w.writeheader()
        for r in ref_runs_in + ref_runs_out:
            w.writerow(r)

    # 2) scan molecules
    fields = ["molecule", "mol_len", "n_frag", "n_runs", "run_start", "run_end", "run_bp", "units",
              "left_bp", "left_frags", "right_bp", "right_frags", "rdna_frac", "max_run_units"]
    n_mol = 0
    n_hit = 0
    units_hist = {}
    maxrun_hist = {}
    fragsize_fh = open(out / "signature_fragment_sizes_ge4.tsv", "w")
    fragsize_fh.write("molecule\tsize_kb\tclass\n")
    rng = random.Random(7)
    shuffled_pool = []
    with open(out / "molecule_rdna_runs.tsv", "w") as oh:
        w = csv.writer(oh, delimiter="\t")
        w.writerow(fields)
        for mid, ln, frags in read_maps(args.molecules):
            n_mol += 1
            if len(shuffled_pool) < args.shuffle_n:
                shuffled_pool.append(frags)
            else:
                k = rng.randrange(n_mol)
                if k < args.shuffle_n:
                    shuffled_pool[k] = frags
            runs = find_runs(frags, args.min_units)
            if not runs:
                continue
            n_hit += 1
            cum = [0]
            for f in frags:
                cum.append(cum[-1] + f)
            # summarise the longest run; outer boundaries over all runs
            i0 = min(r[0] for r in runs)
            i1 = max(r[1] for r in runs)
            units = sum(r[2] for r in runs)
            rs, re_ = cum[i0], cum[i1 + 1]
            units_hist[units] = units_hist.get(units, 0) + 1
            mru = max(r[2] for r in runs)
            maxrun_hist[mru] = maxrun_hist.get(mru, 0) + 1
            if mru >= 4:
                for r in runs:
                    for f in frags[r[0]:r[1] + 1]:
                        fragsize_fh.write(f"{mid}\t{f / 1000:.3f}\t{frag_class(f)}\n")
            w.writerow([mid, ln, len(frags), len(runs), rs, re_, re_ - rs, units,
                        rs, i0, ln - re_, len(frags) - 1 - i1, round((re_ - rs) / ln, 4), mru])
    fragsize_fh.close()

    # 3) shuffled-fragment control (destroys order, keeps size distribution)
    shuf_hits = 0
    shuf_maxrun = {}
    for frags in shuffled_pool:
        f2 = frags[:]
        rng.shuffle(f2)
        r2 = find_runs(f2, args.min_units)
        shuf_hits += bool(r2)
        if r2:
            m2 = max(x[2] for x in r2)
            shuf_maxrun[m2] = shuf_maxrun.get(m2, 0) + 1

    summary = {
        "signature": {"S_kb": [S_LO / 1e3, S_HI / 1e3], "L_kb": [L_LO / 1e3, L_HI / 1e3], "merged_unit_kb": [M_LO / 1e3, M_HI / 1e3],
                      "min_units": args.min_units},
        "refmap_runs_in_arrays": len(ref_runs_in),
        "refmap_runs_outside_arrays": len(ref_runs_out),
        "refmap_units_in_arrays": sum(r["units"] for r in ref_runs_in),
        "refmap_units_outside_arrays": sum(r["units"] for r in ref_runs_out),
        "refmap_outside_max_units": max([r["units"] for r in ref_runs_out], default=0),
        "molecules_scanned": n_mol,
        "molecules_with_run": n_hit,
        "units_hist": dict(sorted(units_hist.items())),
        "max_run_units_hist": dict(sorted(maxrun_hist.items())),
        "shuffled_max_run_units_hist": dict(sorted(shuf_maxrun.items())),
        "shuffled_control_n": len(shuffled_pool),
        "shuffled_control_hits": shuf_hits,
        "shuffled_control_rate": shuf_hits / max(1, len(shuffled_pool)),
    }
    (out / "signature_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
