#!/usr/bin/env python3
"""Addendum (chr13/chr22, see 07): prepare targeted maligner_dp runs.

Outputs in work/addendum/:
  junction_points.json         SpeI sites used as "PJ-tail -> continuation" equivalent points (found by fragment pattern)
  ref_targets.maps             10 acrocentric p-arm windows (stage-1 windows) + 2 hypothesis contigs:
        HYB13  = chr22_Hap1[0 .. PJ1-tail site ~4.442 Mb]  + chr13_Hap1[PJ-tail site ~3.123 Mb .. window end]
                 (distal A + array 1 + PJ1 continuing as the pat chr13 proximal p-arm = misjoin hypothesis of 21)
        HYB22c = chr22_Hap1[0 .. ~4.442 Mb] + chr22_Hap1[PJ2-tail site ~7.18 Mb .. window end]
                 (array 1 + PJ1 continuing as the pat chr22 proximal p-arm, block B + array 2 skipped)
  ref_single/<contig>.maps     one map per target contig (per-contig best score -> exact margins)
  insilico_windows.maps        in-silico pseudo-molecules (350 kb, step 50 kb, whole fragments) tiled over
                               chr13_Hap1 0-3.45 Mb and chr22_Hap1 3.5-7.35 Mb (map-level paralogy)
  set_L.maps                   every stage-2 molecule (parts signature, b1_extra, acro_extra) with ANY reported
                               alignment (score_per_inner_chunk <= 7) overlapping chr22_Hap1 3.5-5.1 Mb or
                               chr13_Hap1 0-3.6 Mb  -> aligned to ref_targets.maps
  set_S.maps                   molecules of interest for per-contig margins (Q1/Q2/Q3; see 07)
  tasks.*.tsv                  SGE task tables for scripts/03_maligner_dp_task.sh
"""
from __future__ import annotations

import csv
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
W = D / "work/addendum"
ACRO_WIN = D / "work/refmap/acro_windows.SpeI.smooth1k.maligner.maps"
FULL = D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps"
MOL = D / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps"
T = D / "results/tables"


def read_frags(path, keep=None):
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if keep is None or p[0] in keep:
            out[p[0]] = np.array([int(x) for x in p[3:]], dtype=np.int64)
    return out


def map_line(name, fr):
    return f"{name}\t{int(fr.sum())}\t{len(fr)}\t" + "\t".join(str(int(x)) for x in fr) + "\n"


def find_site(fr, lo, hi, next_frag_kb, tol_kb=3.0):
    """index k of the site (cum[k]) in [lo,hi] followed by a fragment of ~next_frag_kb."""
    cum = np.concatenate([[0], np.cumsum(fr)])
    hits = [k for k in range(len(fr)) if lo <= cum[k] <= hi and abs(fr[k] / 1e3 - next_frag_kb) <= tol_kb]
    assert len(hits) == 1, (lo, hi, next_frag_kb, hits)
    return hits[0], int(cum[hits[0]])


def main():
    W.mkdir(parents=True, exist_ok=True)
    (W / "ref_single").mkdir(exist_ok=True)
    (W / "aln").mkdir(exist_ok=True)
    win = read_frags(ACRO_WIN)
    full = read_frags(FULL, keep={f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)})

    # equivalent "PJ tail -> continuation" sites: site before the large (37-56 kb) fragment that ends the PJ-tail motif
    # (... 6.7 6.8 10.3 3.3 3.3 | 52.4 ...); see README addendum.
    pts = {}
    for key, c, lo, hi, nxt in [("chr22_Hap1_PJ1_to_blockB", "chr22_Hap1", 4.40e6, 4.46e6, 52.4),
                                ("chr13_Hap1_PJ_to_chr13prox", "chr13_Hap1", 3.10e6, 3.13e6, 37.7),
                                ("chr22_Hap1_PJ2_to_chr22prox", "chr22_Hap1", 7.10e6, 7.30e6, 51.1),
                                ("chr22_Hap2_PJ_to_chr22prox", "chr22_Hap2", 4.60e6, 4.70e6, 51.2),
                                ("chr13_Hap1_distalcopy_to_blockBcopy", "chr13_Hap1", 0.30e6, 0.40e6, 56.4)]:
        k, pos = find_site(full[c], lo, hi, nxt)
        pts[key] = {"contig": c, "site_index": k, "pos": pos}
    json.dump(pts, open(W / "junction_points.json", "w"), indent=2)
    print(json.dumps(pts, indent=2))

    k22 = pts["chr22_Hap1_PJ1_to_blockB"]["site_index"]
    k13 = pts["chr13_Hap1_PJ_to_chr13prox"]["site_index"]
    k22b = pts["chr22_Hap1_PJ2_to_chr22prox"]["site_index"]
    hyb = {"HYB13": np.concatenate([win["chr22_Hap1"][:k22], win["chr13_Hap1"][k13:]]),
           "HYB22c": np.concatenate([win["chr22_Hap1"][:k22], win["chr22_Hap1"][k22b:]])}
    meta = {"HYB13": {"junction_pos": int(win["chr22_Hap1"][:k22].sum()), "left": "chr22_Hap1:0-%d" % pts["chr22_Hap1_PJ1_to_blockB"]["pos"],
                      "right": "chr13_Hap1:%d-window_end" % pts["chr13_Hap1_PJ_to_chr13prox"]["pos"],
                      "right_offset": pts["chr13_Hap1_PJ_to_chr13prox"]["pos"] - int(win["chr22_Hap1"][:k22].sum())},
            "HYB22c": {"junction_pos": int(win["chr22_Hap1"][:k22].sum()), "left": "chr22_Hap1:0-%d" % pts["chr22_Hap1_PJ1_to_blockB"]["pos"],
                       "right": "chr22_Hap1:%d-window_end" % pts["chr22_Hap1_PJ2_to_chr22prox"]["pos"],
                       "right_offset": pts["chr22_Hap1_PJ2_to_chr22prox"]["pos"] - int(win["chr22_Hap1"][:k22].sum())}}
    json.dump(meta, open(W / "hybrid_contigs.json", "w"), indent=2)
    with open(W / "ref_targets.maps", "w") as fh:
        for c, fr in list(win.items()) + list(hyb.items()):
            fh.write(map_line(c, fr))
            (W / "ref_single" / f"{c}.maps").write_text(map_line(c, fr))

    # in-silico pseudo-molecules
    n = 0
    with open(W / "insilico_windows.maps", "w") as fh:
        for c, lo, hi in [("chr13_Hap1", 0, 3.45e6), ("chr22_Hap1", 3.5e6, 7.35e6)]:
            fr = full[c]
            cum = np.concatenate([[0], np.cumsum(fr)])
            for s in np.arange(lo, hi - 350_000 + 1, 50_000):
                i0 = int(np.searchsorted(cum, s))
                i1 = int(np.searchsorted(cum, s + 350_000, side="right")) - 1
                if i1 - i0 < 6:
                    continue
                fh.write(map_line(f"insilico_{c}_{int(cum[i0])}_{int(cum[i1])}", fr[i0:i1]))
                n += 1
    print("in-silico windows", n)

    # set L
    cols = ["query_map", "ref_map", "ref_start_bp", "ref_end_bp", "score_per_inner_chunk"]
    fs = sorted(glob.glob(str(D / "work/b2_gw/aln/*.gw.aln")))
    df = pd.concat([pd.read_csv(f, sep="\t", usecols=cols) for f in fs if Path(f).stat().st_size > 0], ignore_index=True)
    df = df[df.score_per_inner_chunk <= 7.0]
    m = ((df.ref_map == "chr22_Hap1") & (df.ref_start_bp < 5.1e6) & (df.ref_end_bp > 3.5e6)) | \
        ((df.ref_map == "chr13_Hap1") & (df.ref_start_bp < 3.6e6))
    L = set(df.loc[m, "query_map"])
    print("set L molecules", len(L))
    S = set()
    jm = pd.read_csv(T / "opgen_rdna_junction_molecules.tsv", sep="\t")
    S |= set(jm[jm.array_id.isin(["hap1__chr13_2588786_2908600", "hap1__chr22_3782478_4228109", "hap1__chr22_6685133_6962898"])].molecule)
    S |= L & set(df.loc[((df.ref_map == "chr22_Hap1") & (df.ref_start_bp < 4.6e6) & (df.ref_end_bp > 4.1e6)) |
                        ((df.ref_map == "chr13_Hap1") & (df.ref_start_bp < 3.2e6)), "query_map"])
    print("set S candidates (before best-placement filter in 07)", len(S))
    chunk = 100
    with open(MOL) as fh, open(W / "set_L.maps", "w") as lh, open(W / "set_S.maps", "w") as sh:
        for line in fh:
            q = line.split("\t", 1)[0]
            if q in L:
                lh.write(line)
            if q in S:
                sh.write(line)
    # split L into chunks
    lines = open(W / "set_L.maps").readlines()
    (W / "split").mkdir(exist_ok=True)
    tl = []
    for i in range(0, len(lines), chunk):
        p = W / "split" / f"L_{i // chunk:04d}.maps"
        p.write_text("".join(lines[i:i + chunk]))
        tl.append(f"{p}\t{W / 'ref_targets.maps'}\t{W / 'aln' / (p.stem + '.targets.aln')}\n")
    (W / "tasks.L.tsv").write_text("".join(tl))
    ts = [f"{W / 'set_S.maps'}\t{W / 'ref_single' / (c + '.maps')}\t{W / 'aln' / ('S.' + c + '.aln')}\n" for c in list(win) + list(hyb)]
    ts += [f"{W / 'insilico_windows.maps'}\t{W / 'ref_targets.maps'}\t{W / 'aln' / 'insilico.targets.aln'}\n"]
    (W / "tasks.S.tsv").write_text("".join(ts))
    json.dump({"set_L": len(L), "set_S": len(S), "insilico_windows": n, "L_chunks": len(tl)}, open(W / "prep_summary.json", "w"), indent=2)


if __name__ == "__main__":
    main()
