#!/usr/bin/env python3
"""32 / KI_P_LC3 (chr15_Hap1:0-2,395,397, paternal chr15 distal p-arm): prepare targeted maligner_dp runs.

Adapted from 27_OpGen_rDNA_Validation/scripts/08_addendum_targeted_prep.py (copied logic; 27 is read-only here).
All inputs are read from analysis 27 (OpGen SpeI molecule maps, in-silico diploid SpeI map, stage-2 genome-wide
maligner_dp alignments of parts signature + b1_extra + acro_extra; acro_extra makes the set of molecules whose accepted
best placement lies in an acrocentric p-arm window complete).

Outputs in work/targeted/:
  ref_single/<contig>.maps   the 10 acrocentric p-arm windows (27 stage-1 windows), one map per file
                             -> per-contig best score of every molecule -> exact placement margins (not top-30 limited)
  insilico_windows.maps      in-silico pseudo-molecules (350 kb, step 50 kb, whole fragments) tiled over the distal
                             p-arm (p-ter .. first array start + 50 kb) of all 10 acrocentric contigs (map paralogy)
  set_D.maps                 every stage-2 molecule with ANY reported alignment (score_per_inner_chunk <= 7) overlapping
                             a distal p-arm window [0, first array start + 100 kb] of any acrocentric contig
  split/D_*.maps, tasks.tsv  SGE task table for scripts/03_maligner_dp_task.sh (chunks x 10 single-contig maps + in-silico)
"""
from __future__ import annotations

import csv
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

P1 = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses")
D27 = P1 / "27_OpGen_rDNA_Validation"
D = P1 / "32_OpticalMap_LC3_chr15"
W = D / "work/targeted"
ACRO_WIN = D27 / "work/refmap/acro_windows.SpeI.smooth1k.maligner.maps"
FULL = D27 / "work/refmap/diploid.SpeI.smooth1k.maligner.maps"
MOL = D27 / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps"
ARRAYS = P1 / "26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv"
ACRO = [f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)]
CHUNK = 250


def read_frags(path, keep=None):
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if keep is None or p[0] in keep:
            out[p[0]] = np.array([int(x) for x in p[3:]], dtype=np.int64)
    return out


def map_line(name, fr):
    return f"{name}\t{int(fr.sum())}\t{len(fr)}\t" + "\t".join(str(int(x)) for x in fr) + "\n"


def first_array_start():
    a0 = {}
    for a in csv.DictReader(open(ARRAYS), delimiter="\t"):
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        a0[c] = min(a0.get(c, 10**12), int(a["start"]))
    return a0


def main():
    for sub in ("ref_single", "aln", "split"):
        (W / sub).mkdir(parents=True, exist_ok=True)
    win = read_frags(ACRO_WIN)
    full = read_frags(FULL, keep=set(ACRO))
    a0 = first_array_start()
    for c in ACRO:
        (W / "ref_single" / f"{c}.maps").write_text(map_line(c, win[c]))

    # in-silico pseudo-molecules over every distal p-arm
    n = 0
    with open(W / "insilico_windows.maps", "w") as fh:
        for c in ACRO:
            fr = full[c]
            cum = np.concatenate([[0], np.cumsum(fr)])
            hi = a0[c] + 50_000
            for s in np.arange(0, hi - 350_000 + 1, 50_000):
                i0 = int(np.searchsorted(cum, s))
                i1 = int(np.searchsorted(cum, s + 350_000, side="right")) - 1
                if i1 - i0 < 6:
                    continue
                fh.write(map_line(f"insilico_{c}_{int(cum[i0])}_{int(cum[i1])}", fr[i0:i1]))
                n += 1
    print("in-silico windows", n)

    # set D: molecules with any stage-2 alignment touching any distal p-arm window
    cols = ["query_map", "ref_map", "ref_start_bp", "ref_end_bp", "score_per_inner_chunk"]
    fs = sorted(glob.glob(str(D27 / "work/b2_gw/aln/*.gw.aln")))
    df = pd.concat([pd.read_csv(f, sep="\t", usecols=cols) for f in fs if Path(f).stat().st_size > 0], ignore_index=True)
    df = df[(df.score_per_inner_chunk <= 7.0) & df.ref_map.isin(ACRO)]
    lim = df.ref_map.map(lambda c: a0[c] + 100_000)
    m = df.ref_start_bp < lim
    Dset = set(df.loc[m, "query_map"])
    lc3 = set(df.loc[m & (df.ref_map == "chr15_Hap1"), "query_map"])
    print("set D molecules", len(Dset), "of which touching chr15_Hap1 distal window", len(lc3))
    with open(MOL) as fh, open(W / "set_D.maps", "w") as dh:
        for line in fh:
            if line.split("\t", 1)[0] in Dset:
                dh.write(line)
    lines = open(W / "set_D.maps").readlines()
    tl = []
    for i in range(0, len(lines), CHUNK):
        p = W / "split" / f"D_{i // CHUNK:04d}.maps"
        p.write_text("".join(lines[i:i + CHUNK]))
        for c in ACRO:
            tl.append(f"{p}\t{W / 'ref_single' / (c + '.maps')}\t{W / 'aln' / (p.stem + '.' + c + '.aln')}\n")
    for c in ACRO:
        tl.append(f"{W / 'insilico_windows.maps'}\t{W / 'ref_single' / (c + '.maps')}\t{W / 'aln' / ('insilico.' + c + '.aln')}\n")
    (W / "tasks.tsv").write_text("".join(tl))
    json.dump({"set_D": len(Dset), "set_D_touching_chr15_Hap1_distal": len(lc3), "insilico_windows": n,
               "chunks": (len(lines) + CHUNK - 1) // CHUNK, "tasks": len(tl), "first_array_start": a0},
              open(W / "prep_summary.json", "w"), indent=2)


if __name__ == "__main__":
    main()
