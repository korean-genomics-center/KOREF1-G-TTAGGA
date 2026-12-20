#!/usr/bin/env python3
"""Addendum supplement (run after 07):
 (a) IGS-fragment composition of each assembled array (in-silico SpeI): number of ~27 kb IGS fragments (25.5-28.5 kb)
     -> is the 27 kb IGS signature of pat chr22 array 1 unique among the 11 arrays?  Plus, for every junction molecule of
     the pat chr13 array and of pat chr22 array 1, the number of in-array molecule fragments sized 25.5-28.5 kb
     (rescaled), i.e. whether the molecule itself carries 27 kb IGS units.
 (b) paralog-family depth: accepted (strict) best-placement depth over the SpeI-map-identical windows
     chr13_Hap1 1.90-2.40 Mb  ==  chr22_Hap1 6.00-6.50 Mb (block B)  ~=  chr13_Hap2 1.82-2.32 Mb
     (equivalences from addendum_chr13_chr22_insilico_paralogy.tsv), compared with single-copy distal p-arm depth.
Outputs results/tables/addendum_chr13_chr22_igs27_by_array.tsv, addendum_chr13_chr22_igs27_by_molecule.tsv,
        addendum_chr13_chr22_paralog_family_depth.tsv
"""
from __future__ import annotations

import csv
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
T = D / "results/tables"
ARRAYS = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv")
COLS = ["query_map", "ref_map", "is_forward", "ref_start_bp", "ref_end_bp", "total_rescaled_score", "m_score",
        "query_scaling_factor", "score_per_inner_chunk", "chunk_string"]


def read_maps(path, keep=None):
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if keep is None or p[0] in keep:
            out[p[0]] = np.concatenate([[0], np.cumsum(np.array([int(x) for x in p[3:]], dtype=np.int64))])
    return out


def chunks(row):
    return [tuple(int(x) for x in c.split(",")) for c in row["chunk_string"].strip(";").split(";")]


def main():
    refcum = read_maps(D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps")
    arrays = list(csv.DictReader(open(ARRAYS), delimiter="\t"))
    rows = []
    for a in arrays:
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        s, e = int(a["start"]), int(a["end"])
        x = refcum[c]
        ins = x[(x >= s) & (x <= e)]
        fr = np.diff(ins)
        igs = fr[(fr >= 22_000) & (fr <= 40_000)]
        rows.append({"array_id": a["array_id"], "contig": c, "length_bp": e - s, "IGS_frags": len(igs),
                     "IGS_frags_25.5_28.5kb": int(((igs >= 25_500) & (igs <= 28_500)).sum()),
                     "IGS_sizes_kb": ",".join(f"{v/1e3:.1f}" for v in igs)})
    pd.DataFrame(rows).to_csv(T / "addendum_chr13_chr22_igs27_by_array.tsv", sep="\t", index=False)

    # molecule-level: junction molecules of pat chr13 array and pat chr22 array 1 (best placement, stage 2)
    jm = pd.read_csv(T / "opgen_rdna_junction_molecules.tsv", sep="\t")
    sel = jm[jm.array_id.isin(["hap1__chr13_2588786_2908600", "hap1__chr22_3782478_4228109"])]
    want = set(sel.molecule)
    fs = sorted(glob.glob(str(D / "work/b2_gw/aln/*.gw.aln")))
    df = pd.concat([pd.read_csv(f, sep="\t", usecols=COLS) for f in fs if Path(f).stat().st_size > 0], ignore_index=True)
    df = df[df.query_map.isin(want)].sort_values(["query_map", "total_rescaled_score"]).groupby("query_map").head(1)
    best = {r["query_map"]: r for r in df.to_dict("records")}
    mrows = []
    for r in sel.itertuples():
        b = best[r.molecule]
        a = [x for x in arrays if x["array_id"] == r.array_id][0]
        s, e = int(a["start"]), int(a["end"])
        cum = refcum[b["ref_map"]]
        sc = b["query_scaling_factor"]
        mol_igs = []
        for qs, qe, qbp, rs, re_, rbp in chunks(b)[1:-1]:
            r0, r1 = cum[rs], cum[re_]
            if r0 >= s and r1 <= e and 22_000 <= qbp * sc <= 40_000:
                mol_igs.append(qbp * sc)
        mol_igs = np.array(mol_igs)
        mrows.append({"array_id": r.array_id, "molecule": r.molecule, "side": "distal" if r.junction_distal else "proximal",
                      "unique": r.alt_classes == "none", "extent_into_array_bp": int(max(r.extent_from_distal_bp, r.extent_from_proximal_bp)),
                      "mol_IGS_frags_in_array": len(mol_igs),
                      "mol_IGS_frags_25.5_28.5kb": int(((mol_igs >= 25_500) & (mol_igs <= 28_500)).sum()),
                      "mol_IGS_sizes_kb": ",".join(f"{v/1e3:.1f}" for v in sorted(mol_igs))})
    M = pd.DataFrame(mrows)
    M.to_csv(T / "addendum_chr13_chr22_igs27_by_molecule.tsv", sep="\t", index=False)

    # paralog-family depth
    bins = pd.read_csv(T / "addendum_chr13_chr22_q2_distal_parm_depth_bins.tsv", sep="\t")
    # strict accepted depth on block B is not in the distal-bin table (block B lies proximal of array 1); recompute
    acc_cols = ["query_map", "ref_map", "ref_start_bp", "ref_end_bp", "total_rescaled_score", "m_score", "score_per_inner_chunk", "chunk_string"]
    all_ = pd.concat([pd.read_csv(f, sep="\t", usecols=acc_cols) for f in fs if Path(f).stat().st_size > 0], ignore_index=True)
    all_ = all_.sort_values(["query_map", "total_rescaled_score"]).groupby("query_map").head(1)
    summ = json.load(open(T / "opgen_rdna_summary.json"))
    S, Mth = summ["threshold"]["max_score_per_inner_chunk"], summ["threshold"]["max_m_score"]

    def depth(contig, lo, hi, tier_m):
        g = all_[(all_.ref_map == contig) & (all_.score_per_inner_chunk <= S) & (all_.m_score <= tier_m)]
        tot = 0.0
        for r in g.to_dict("records"):
            st = np.sort([refcum[contig][c[4]] for c in chunks(r)[:-1]])
            if len(st) < 2:
                continue
            tot += max(0, min(st[-1], hi) - max(st[0], lo))
        return tot / (hi - lo)
    fam = [("chr13_Hap1", 1_900_000, 2_400_000, "pat chr13 restored distal p-arm"),
           ("chr22_Hap1", 5_998_000, 6_498_000, "pat chr22 block B (SpeI-identical to chr13_Hap1 window)"),
           ("chr13_Hap2", 1_815_400, 2_315_400, "mat chr13 distal (near-identical, 0-20 score units)")]
    frows = []
    for c, lo, hi, lab in fam:
        frows.append({"contig": c, "start": lo, "end": hi, "label": lab,
                      "depth_strict_accepted": round(depth(c, lo, hi, Mth), 2), "depth_spc_only": round(depth(c, lo, hi, 0.0 + 1e9), 2)})
    F = pd.DataFrame(frows)
    single = bins[(bins.informative_ge5_sites_per_100kb) & (~bins.contig.isin(["chr13_Hap1", "chr13_Hap2"]))]
    ref_row = {"contig": "single-copy reference", "start": None, "end": None,
               "label": "median over informative 100-kb distal p-arm bins of the 8 other acrocentric contigs",
               "depth_strict_accepted": round(float(single.depth_accepted.median()), 2), "depth_spc_only": round(float(single.depth_spc_only.median()), 2)}
    F = pd.concat([F, pd.DataFrame([ref_row]), pd.DataFrame([{"contig": "family_sum", "label": "sum of the 3 paralogous windows",
                                                               "depth_strict_accepted": round(F.depth_strict_accepted.sum(), 2),
                                                               "depth_spc_only": round(F.depth_spc_only.sum(), 2)}])], ignore_index=True)
    F["copies_implied_by_sum"] = None
    F.loc[F.contig == "family_sum", "copies_implied_by_sum"] = [
        f"strict {F.depth_strict_accepted.iloc[-1] / ref_row['depth_strict_accepted']:.2f}; spc_only {F.depth_spc_only.iloc[-1] / ref_row['depth_spc_only']:.2f}"]
    F.to_csv(T / "addendum_chr13_chr22_paralog_family_depth.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).drop(columns=["IGS_sizes_kb"]).to_string())
    print(M.groupby(["array_id", "side"]).agg(n=("molecule", "size"), with27=("mol_IGS_frags_25.5_28.5kb", lambda x: int((x > 0).sum()))).to_string())
    print(F.to_string())


if __name__ == "__main__":
    main()
