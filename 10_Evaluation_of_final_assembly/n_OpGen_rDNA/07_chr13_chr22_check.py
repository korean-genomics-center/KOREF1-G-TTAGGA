#!/usr/bin/env python3
"""Addendum: OpGen evidence on the paternal chr13/chr22 p-arm questions raised by analysis 21 (chr13_chr22_check).

Inputs:
  * stage-2 genome-wide diploid alignments, all three parts (signature, b1_extra, acro_extra).  acro_extra = every
    molecule with a stage-1 acrocentric-window alignment at score_per_inner_chunk <= 5.75 (acceptance threshold) not
    already in the other parts, so the set of molecules whose accepted best placement lies in an acrocentric p-arm
    window is complete.
  * targeted runs from scripts/08_addendum_targeted_prep.py (work/addendum/aln):
      S.<contig>.aln         molecules of interest vs single contigs (10 acrocentric windows + HYB13 + HYB22c)
                             -> per-contig best total_rescaled_score -> exact margins (not limited to the top-30)
      L_*.targets.aln        all molecules touching chr22_Hap1 3.5-5.1 / chr13_Hap1 0-3.6 Mb vs acro windows + hybrids
      insilico.targets.aln   in-silico reference windows (350 kb) vs acro windows + hybrids (map-level paralogy)

Rules (same as 05): accepted = spc <= 5.75 and m_score <= -12; unique = no other distinct locus within 3.0;
anchor = >= 20 kb and >= 3 matched sites (strict: >= 50 kb and >= 5).

Outputs results/tables/addendum_chr13_chr22_*.tsv and addendum_chr13_chr22_summary.json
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
W = D / "work/addendum"
ARRAYS = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv")
DELTA = 3.0
J0, J1 = 4_228_109, 4_445_000          # low-confidence interval (21): array-1 end .. 4.445 Mb
A1 = (3_782_478, 4_228_109)            # pat chr22 array 1
IGS27 = [(4_101_122, 4_128_127), (4_141_619, 4_168_630)]   # the two 27.0 kb IGS fragments of array 1 (all other IGS ~31 kb)
A13 = (2_588_786, 2_908_600)           # pat chr13 array
TIER_NAME = {0: "none(spc>5.75)", 1: "accepted", 2: "m<=-8", 3: "spc_only"}
ACRO = [f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)]
TARGETS = ACRO + ["HYB13", "HYB22c"]
COLS = ["query_map", "ref_map", "is_forward", "query_start", "query_end", "ref_start", "ref_end", "ref_start_bp", "ref_end_bp",
        "total_rescaled_score", "m_score", "query_scaling_factor", "score_per_inner_chunk", "num_matched_chunks",
        "query_misses", "ref_misses", "chunk_string"]


def read_maps(path, keep=None):
    out = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if keep is not None and p[0] not in keep:
                continue
            out[p[0]] = np.concatenate([[0], np.cumsum(np.array([int(x) for x in p[3:]], dtype=np.int64))])
    return out


def read_alns(paths):
    fs = [f for f in paths if Path(f).exists() and Path(f).stat().st_size > 0]
    return pd.concat([pd.read_csv(f, sep="\t", usecols=COLS) for f in fs], ignore_index=True)


def chunks(row):
    return [tuple(int(x) for x in c.split(",")) for c in row["chunk_string"].strip(";").split(";")]


def sites(row, refcum):
    """matched SpeI sites (ref bp), sorted"""
    return np.sort(np.array([int(refcum[c[4]]) for c in chunks(row)[:-1]]))


def best_alts(df):
    df = df.sort_values(["query_map", "total_rescaled_score"])
    out = {}
    for q, g in df.groupby("query_map", sort=False):
        rows = g.to_dict("records")
        b = rows[0]
        loci = [(b["ref_map"], b["ref_start_bp"], b["ref_end_bp"])]
        alts = []
        for r in rows[1:]:
            if any(r["ref_map"] == c and r["ref_start_bp"] < e and r["ref_end_bp"] > s for c, s, e in loci):
                continue
            loci.append((r["ref_map"], r["ref_start_bp"], r["ref_end_bp"]))
            alts.append(r)
        out[q] = (b, alts)
    return out


def anchored(st, side_mask_sites, ref_edge, bp, n):
    x = side_mask_sites
    return len(x) >= n and (np.abs(x - ref_edge).max() if len(x) else 0) >= bp


def residuals(b, refcum, lo, hi):
    """per matched chunk with ref interval overlapping [lo,hi]: (ref_start, ref_end, mol*scale - ref, z, q_miss, r_miss)"""
    out = []
    sc = b["query_scaling_factor"]
    for qs, qe, qbp, rs, re_, rbp in chunks(b)[1:-1]:
        r0, r1 = int(refcum[rs]), int(refcum[re_])
        if r1 > lo and r0 < hi:
            d = qbp * sc - rbp
            out.append((r0, r1, d, d / max(500.0, 0.05 * rbp), abs(qe - qs) - 1, (re_ - rs) - 1))
    return out


def fmt_res(res):
    return ";".join(f"{a/1e6:.3f}-{b/1e6:.3f}:{d/1e3:+.1f}" + ("" if (qm == 0 and rm == 0) else f"[q{qm}r{rm}]") for a, b, d, z, qm, rm in res)


def main():
    summ = json.load(open(T / "opgen_rdna_summary.json"))
    S, M = summ["threshold"]["max_score_per_inner_chunk"], summ["threshold"]["max_m_score"]
    refcum = read_maps(D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps")
    tgtcum = read_maps(W / "ref_targets.maps")
    hyb = json.load(open(W / "hybrid_contigs.json"))
    pts = json.load(open(W / "junction_points.json"))
    arrays = list(csv.DictReader(open(ARRAYS), delimiter="\t"))
    arr_by = {}
    for a in arrays:
        arr_by.setdefault(a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2"), []).append((int(a["start"]), int(a["end"]), a["array_id"]))

    df = read_alns(sorted(glob.glob(str(D / "work/b2_gw/aln/*.gw.aln"))))
    parts = {p: sum(1 for _ in open(D / f"work/b2_gw/candidates.{p}.maps")) for p in ("signature", "b1_extra", "acro_extra")}
    mol = best_alts(df)
    qcum = read_maps(D / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps", keep=set(mol) | set(read_maps(W / "set_S.maps")))

    def accepted(r):
        return r["score_per_inner_chunk"] <= S and r["m_score"] <= M

    def tier(r):
        """1 = accepted (spc<=5.75, m<=-12; 0.93% decoys genome-wide); 2 = spc<=5.75, m<=-8 (5.7%); 3 = spc<=5.75 only (10.4%)"""
        if r["score_per_inner_chunk"] > S:
            return 0
        return 1 if r["m_score"] <= M else (2 if r["m_score"] <= -8.0 else 3)

    def cross_ok(st, pos, bp, n):
        l, r = st[st < pos], st[st > pos]
        return len(l) >= n and len(r) >= n and pos - l.min() >= bp and r.max() - pos >= bp

    def is_unique(b, alts):
        return not any(r["total_rescaled_score"] - b["total_rescaled_score"] <= DELTA for r in alts)

    def gw_margin(b, alts, pred):
        x = [r["total_rescaled_score"] - b["total_rescaled_score"] for r in alts if pred(r)]
        return round(min(x), 2) if x else None

    # ---------- per-contig best scores of set S (targeted single-contig runs)
    sdf = read_alns([str(W / "aln" / f"S.{c}.aln") for c in TARGETS])
    sdf = sdf.sort_values("total_rescaled_score")
    percontig = {}
    for r in sdf.itertuples():
        percontig.setdefault(r.query_map, {}).setdefault(r.ref_map, r)

    def contig_margins(q, b_score, loc_filter=None):
        d = {}
        pc = percontig.get(q, {})
        for c in TARGETS:
            r = pc.get(c)
            d[c] = (round(r.total_rescaled_score - b_score, 2), int(r.ref_start_bp), int(r.ref_end_bp)) if r is not None else None
        return d

    def mfmt(x):
        return "no_alignment" if x is None else f"{x[0]:+.2f}@{x[1]/1e6:.3f}-{x[2]/1e6:.3f}"

    # =========================== Q1: chr22_Hap1 array-1 PJ ==================================
    jm = pd.read_csv(T / "opgen_rdna_junction_molecules.tsv", sep="\t")
    pj10 = set(jm[(jm.array_id == "hap1__chr22_3782478_4228109") & jm.junction_proximal].molecule)
    rows1 = []
    for q, (b, alts) in mol.items():
        if b["ref_map"] != "chr22_Hap1" or not (b["ref_start_bp"] < 4_600_000 and b["ref_end_bp"] > 4_100_000):
            continue
        st = sites(b, refcum["chr22_Hap1"])
        in_main = q in pj10
        if not (in_main or (tier(b) > 0 and (st > J0).any())):
            continue
        arr = st[(st >= A1[0]) & (st <= J0)]
        mid = st[(st > J0) & (st <= J1)]
        beyond = st[st > J1]
        pj_all = st[st > J0]
        reach_arr = int(J0 - arr.min()) if len(arr) else 0
        reach_beyond = int(beyond.max() - J1) if len(beyond) else 0
        reach_pj = int(pj_all.max() - J0) if len(pj_all) else 0
        a20 = len(arr) >= 3 and reach_arr >= 20_000
        a50 = len(arr) >= 5 and reach_arr >= 50_000
        b20 = len(beyond) >= 3 and reach_beyond >= 20_000
        b50 = len(beyond) >= 5 and reach_beyond >= 50_000
        igs27 = sum(1 for s0, e0 in IGS27 if b["ref_start_bp"] <= s0 and b["ref_end_bp"] >= e0)
        res = residuals(b, refcum["chr22_Hap1"], 4_090_000, 4_500_000)
        res_igs27 = [f"{d/1e3:+.1f}" for a, e, d, z, qm, rm in res if any(a == s0 and e == e0 for s0, e0 in IGS27)]
        pcm = contig_margins(q, b["total_rescaled_score"])
        oth = {c: v for c, v in pcm.items() if c not in ("chr22_Hap1",) and v is not None and not c.startswith("HYB")}
        best_oth = min(oth.items(), key=lambda kv: kv[1][0]) if oth else (None, None)
        rows1.append({
            "molecule": q, "in_main_PJ_set_10": in_main, "accepted": accepted(b), "tier": TIER_NAME[tier(b)], "unique_delta3": is_unique(b, alts),
            **{f"crosses_{p/1e6:.3f}Mb_20kb3": cross_ok(st, p, 20_000, 3) for p in (4_300_000, 4_350_000, 4_400_000, 4_441_938)},
            "orientation": b["is_forward"], "aligned_start": int(b["ref_start_bp"]), "aligned_end": int(b["ref_end_bp"]),
            "first_site": int(st[0]), "last_site": int(st[-1]), "mol_len_bp": int(qcum[q][-1]),
            "score": round(b["total_rescaled_score"], 2), "spc": round(b["score_per_inner_chunk"], 3), "m_score": round(b["m_score"], 2),
            "scaling": round(b["query_scaling_factor"], 4),
            "array1_sites": len(arr), "array1_reach_bp": reach_arr, "array_anchor_20kb3": a20, "array_anchor_50kb5": a50,
            "covers_27kb_IGS_units": igs27, "IGS27_residuals_kb": ";".join(res_igs27),
            "pj_sites_4228_4445": len(mid), "pj_reach_from_4228_bp": reach_pj,
            "sites_beyond_4445": len(beyond), "reach_beyond_4445_bp": reach_beyond,
            "beyond_anchor_20kb3": b20, "beyond_anchor_50kb5": b50,
            "aligned_span_covers_4228_4445": bool(b["ref_start_bp"] <= J0 and b["ref_end_bp"] >= J1),
            "crosses_and_anchored_both_20kb3": bool(a20 and b20), "crosses_and_anchored_both_50kb5": bool(a50 and b50),
            "molecule_end_short_of_4445_bp": int(J1 - b["ref_end_bp"]) if b["ref_end_bp"] < J1 else 0,
            "gw_delta_best_alt_top30": gw_margin(b, alts, lambda r: True),
            "gw_delta_best_non_acro_top30": gw_margin(b, alts, lambda r: r["ref_map"] not in ACRO),
            **{f"d_{c}": mfmt(pcm[c]) for c in TARGETS},
            "d_chr13_Hap1_in_2.5_3.2Mb": (pcm["chr13_Hap1"] is not None and pcm["chr13_Hap1"][1] < 3_200_000 and pcm["chr13_Hap1"][2] > 2_500_000),
            "best_other_acro": f"{best_oth[0]}:{mfmt(best_oth[1])}" if best_oth[0] else "none",
            "best_other_acro_delta": best_oth[1][0] if best_oth[0] else None,
            "window_max_abs_z": round(max(abs(x[3]) for x in res), 2) if res else None,
            "residuals_4.09_4.50Mb_kb(mol-ref)": fmt_res(res),
        })
    q1 = pd.DataFrame(rows1).sort_values(["in_main_PJ_set_10", "accepted", "aligned_start"], ascending=[False, False, True])
    q1.to_csv(T / "addendum_chr13_chr22_q1_chr22_array1_pj.tsv", sep="\t", index=False)

    # =========================== crossing counts ==================================
    acc = {}        # all best placements on acrocentric contigs with spc <= 5.75 (tiers 1-3)
    anyrec = {}
    for q, (b, alts) in mol.items():
        if b["ref_map"] in ACRO and tier(b) > 0:
            acc[q] = (b["ref_map"], b["ref_start_bp"], b["ref_end_bp"], sites(b, refcum[b["ref_map"]]), is_unique(b, alts), tier(b))
    for r in df[(df.score_per_inner_chunk <= S) & (df.m_score <= M) & df.ref_map.isin(ACRO)].to_dict("records"):
        anyrec.setdefault(r["ref_map"], []).append((r["query_map"], r["ref_start_bp"], r["ref_end_bp"], sites(r, refcum[r["ref_map"]])))
    # decoys (3,000 fragment-shuffled molecules, aligned genome-wide like stage 2): best placements, spc <= 5.75
    ddf = read_alns(sorted(glob.glob(str(D / "work/decoy/aln/*.gw.aln"))))
    dec = []
    for q, (b, alts) in best_alts(ddf).items():
        if b["ref_map"] in ACRO and tier(b) > 0:
            dec.append((b["ref_map"], b["ref_start_bp"], b["ref_end_bp"], sites(b, refcum[b["ref_map"]]), tier(b)))
    n_decoys = sum(1 for _ in open(D / "work/decoy/decoys.maps"))

    def crossing(contig, pos, bp=20_000, n=3):
        """counts by tier (cumulative): t1 strict, t2 (m<=-8), t3 (spc only); u* = uniquely placed"""
        k = {"t1": 0, "u1": 0, "t2": 0, "u2": 0, "t3": 0, "u3": 0}
        for c, s0, e0, st, uq, t in acc.values():
            if c == contig and s0 < pos < e0 and cross_ok(st, pos, bp, n):
                for lev in (1, 2, 3):
                    if t <= lev:
                        k[f"t{lev}"] += 1
                        k[f"u{lev}"] += uq
        anyq = {q for q, s0, e0, st in anyrec.get(contig, []) if s0 < pos < e0 and cross_ok(st, pos, bp, n)}
        k["any"] = len(anyq)
        k["decoy_t3"] = sum(1 for c, s0, e0, st, t in dec if c == contig and s0 < pos < e0 and cross_ok(st, pos, bp, n))
        return k

    def nsites(contig, lo, hi):
        x = refcum[contig]
        return int(((x > lo) & (x < hi)).sum())

    rows_c = []

    def add_point(c, p, label, group, offset=None):
        k = crossing(c, p)
        k5 = crossing(c, p, 50_000, 5)
        rows_c.append({"group": group, "contig": c, "pos": int(p), "offset_from_array_end_bp": offset, "label": label,
                       "ref_sites_pos-100kb_pos": nsites(c, p - 100_000, p), "ref_sites_pos_pos+100kb": nsites(c, p, p + 100_000),
                       "crossing_accepted": k["t1"], "crossing_unique": k["u1"],
                       "crossing_m8": k["t2"], "crossing_m8_unique": k["u2"],
                       "crossing_spc_only": k["t3"], "crossing_spc_only_unique": k["u3"],
                       "crossing_any_accepted_record": k["any"],
                       "crossing_accepted_50kb5": k5["t1"], "crossing_unique_50kb5": k5["u1"], "crossing_spc_only_50kb5": k5["t3"],
                       "decoy_crossing_spc_only": k["decoy_t3"]})
    for c in sorted(arr_by):
        for s, e, aid in arr_by[c]:
            for off in range(0, 300_001, 25_000):
                add_point(c, e + off, f"{aid} proximal boundary +{off//1000} kb", "array_PJ_offset_profile", off)
            add_point(c, s, f"{aid} distal boundary (DJ>array)", "array_distal_boundary", 0)
    for k, v in pts.items():
        add_point(v["contig"], v["pos"], k, "PJ_tail_to_continuation_equivalent_site")
    for p in (J1,):
        add_point("chr22_Hap1", p, "chr22_Hap1 4.445 Mb (21: end of low-confidence interval)", "chr22_low_conf_interval")
    for p in range(4_240_000, 4_520_001, 10_000):
        add_point("chr22_Hap1", p, f"chr22_Hap1 {p/1e6:.2f} Mb", "chr22_low_conf_interval")
    # same 10-kb profile over the pat chr13 PJ (identical SpeI pattern 2.907-3.002 = chr22_Hap1 4.227-4.322) as a control
    for p in range(2_920_000, 3_200_001, 10_000):
        add_point("chr13_Hap1", p, f"chr13_Hap1 {p/1e6:.2f} Mb (pat chr13 PJ control)", "chr13_PJ_fine_control")
    for p in (300_000, 400_000, 500_000, 800_000, 1_000_000, 1_700_000, 1_940_000, 2_000_000, 2_200_000, 2_300_000, 2_440_000, 2_500_000):
        add_point("chr13_Hap1", p, f"chr13_Hap1 {p/1e6:.2f} Mb (restored distal p-arm)", "chr13_Hap1_distal")
    for p in (4_600_000, 4_900_000, 5_000_000, 5_800_000, 6_000_000, 6_200_000, 6_400_000, 6_550_000, 6_600_000):
        add_point("chr22_Hap1", p, f"chr22_Hap1 {p/1e6:.2f} Mb (block B; map-level copy in chr13_Hap1 distal)", "chr22_Hap1_blockB")
    cc = pd.DataFrame(rows_c)
    cc.to_csv(T / "addendum_chr13_chr22_crossing_counts.tsv", sep="\t", index=False)
    prof = cc[cc.group == "array_PJ_offset_profile"].pivot_table(index="label", values="crossing_accepted", aggfunc="first")
    pw = cc[cc.group == "array_PJ_offset_profile"].copy()
    pw["array_id"] = pw.label.str.split(" ").str[0]
    pivot = {}
    for metric in ("crossing_accepted", "crossing_unique", "crossing_m8", "crossing_spc_only", "crossing_spc_only_unique",
                   "crossing_any_accepted_record", "decoy_crossing_spc_only", "ref_sites_pos_pos+100kb"):
        t = pw.pivot_table(index="array_id", columns="offset_from_array_end_bp", values=metric, aggfunc="first")
        t.columns = [f"{metric}@+{int(c/1000)}kb" for c in t.columns]
        pivot[metric] = t
    pd.concat(pivot.values(), axis=1).reset_index().to_csv(T / "addendum_chr13_chr22_pj_offset_profile_wide.tsv", sep="\t", index=False)

    # =========================== Q2: distal p-arm depth ==================================
    rows2, rowsb = [], []
    for c in sorted(arr_by):
        a0 = min(s for s, e, _ in arr_by[c])
        bins = np.arange(0, a0 + 100_000, 100_000)
        bins[-1] = a0
        nb = len(bins) - 1
        dep_acc, dep_uni, dep_t3, dep_t3u = np.zeros(nb), np.zeros(nb), np.zeros(nb), np.zeros(nb)
        for q, (cc_, s0, e0, st, u, t) in acc.items():
            if cc_ != c or s0 >= a0 or len(st) < 2:
                continue
            for i in range(nb):
                ov = max(0, min(st[-1], bins[i + 1]) - max(st[0], bins[i]))
                w = ov / (bins[i + 1] - bins[i])
                dep_t3[i] += w
                dep_t3u[i] += w * u
                if t == 1:
                    dep_acc[i] += w
                    dep_uni[i] += w * u
        ns = np.array([nsites(c, bins[i], bins[i + 1]) for i in range(nb)])
        frac = (bins[1:] - bins[:-1]) / 100_000
        inf = (ns / np.maximum(frac, 1e-9)) >= 5      # informative bin: >= 5 SpeI sites per 100 kb
        last = bins[1:] > a0 - 600_000
        for i in range(nb):
            rowsb.append({"contig": c, "bin_start": int(bins[i]), "bin_end": int(bins[i + 1]), "ref_sites": int(ns[i]), "informative_ge5_sites_per_100kb": bool(inf[i]),
                          "depth_accepted": round(dep_acc[i], 2), "depth_unique": round(dep_uni[i], 2),
                          "depth_spc_only": round(dep_t3[i], 2), "depth_spc_only_unique": round(dep_t3u[i], 2)})
        rows2.append({"contig": c, "distal_len_bp": a0, "bins_100kb": nb, "informative_bins": int(inf.sum()),
                      "mean_depth_accepted_all_bins": round(dep_acc.mean(), 2), "mean_depth_unique_all_bins": round(dep_uni.mean(), 2),
                      "mean_depth_accepted_informative": round(dep_acc[inf].mean(), 2) if inf.any() else None,
                      "mean_depth_unique_informative": round(dep_uni[inf].mean(), 2) if inf.any() else None,
                      "frac_informative_bins_unique_ge1": round(float((dep_uni[inf] >= 1).mean()), 3) if inf.any() else None,
                      "mean_depth_unique_last600kb": round(dep_uni[last].mean(), 2),
                      "mean_depth_accepted_last600kb": round(dep_acc[last].mean(), 2),
                      "mean_depth_spc_only_informative": round(dep_t3[inf].mean(), 2) if inf.any() else None,
                      "mean_depth_spc_only_unique_informative": round(dep_t3u[inf].mean(), 2) if inf.any() else None,
                      "informative_bins_beyond_600kb": int((inf & ~last).sum()),
                      "mean_depth_unique_informative_beyond_600kb": round(dep_uni[inf & ~last].mean(), 2) if (inf & ~last).any() else None,
                      "mean_depth_accepted_informative_beyond_600kb": round(dep_acc[inf & ~last].mean(), 2) if (inf & ~last).any() else None})
    pd.DataFrame(rows2).to_csv(T / "addendum_chr13_chr22_q2_distal_parm_depth.tsv", sep="\t", index=False)
    pd.DataFrame(rowsb).to_csv(T / "addendum_chr13_chr22_q2_distal_parm_depth_bins.tsv", sep="\t", index=False)

    # =========================== Q2/Q3: pat chr13 junction molecules ==================================
    sel = jm[jm.array_id == "hap1__chr13_2588786_2908600"]
    rows3 = []
    for r in sel.itertuples():
        b, alts = mol[r.molecule]
        st = sites(b, refcum["chr13_Hap1"])
        pcm = contig_margins(r.molecule, b["total_rescaled_score"])
        res = residuals(b, refcum["chr13_Hap1"], A13[0] - 300_000, A13[1] + 300_000)
        arr_res = [x for x in res if x[0] >= A13[0] and x[1] <= A13[1]]
        n_igs_short = sum(1 for x in arr_res if 25_000 < x[1] - x[0] < 40_000 and x[2] < -3_000)
        oth = {c: v for c, v in pcm.items() if c != "chr13_Hap1" and v is not None and not c.startswith("HYB")}
        best_oth = min(oth.items(), key=lambda kv: kv[1][0]) if oth else (None, None)
        rows3.append({
            "molecule": r.molecule, "side": "distal" if r.junction_distal else "proximal", "unique_delta3": r.alt_classes == "none",
            "aligned_start": int(b["ref_start_bp"]), "aligned_end": int(b["ref_end_bp"]), "first_site": int(st[0]), "last_site": int(st[-1]),
            "mol_len_bp": int(r.mol_len_bp), "score": round(b["total_rescaled_score"], 2), "spc": round(b["score_per_inner_chunk"], 3), "m_score": round(b["m_score"], 2),
            "distal_sites": r.distal_sites, "distal_reach_bp": r.distal_reach_bp, "array_sites": r.array_sites,
            "proximal_sites": r.proximal_sites, "proximal_reach_bp": r.proximal_reach_bp,
            "anchor_strict_50kb5": bool((r.junction_distal and r.distal_sites >= 5 and r.distal_reach_bp >= 50_000) or (r.junction_proximal and r.proximal_sites >= 5 and r.proximal_reach_bp >= 50_000)),
            "extent_into_array_ref_bp": int(max(r.extent_from_distal_bp, r.extent_from_proximal_bp)),
            "extent_into_array_mol_bp": int(max(r.extent_from_distal_mol_bp, r.extent_from_proximal_mol_bp)),
            "anchor_within_PJ_segment_identical_to_chr22_PJ1": bool(r.junction_proximal and st[-1] <= 3_002_000),
            "gw_delta_best_alt_top30": gw_margin(b, alts, lambda x: True),
            **{f"d_{c}": mfmt(pcm[c]) for c in TARGETS},
            "best_other_acro": f"{best_oth[0]}:{mfmt(best_oth[1])}" if best_oth[0] else "none",
            "best_other_acro_delta": best_oth[1][0] if best_oth[0] else None,
            "n_array_IGS_frags_mol_shorter_3kb": n_igs_short,
            "residuals_kb(mol-ref)": fmt_res(res),
        })
    q3 = pd.DataFrame(rows3).sort_values(["side", "unique_delta3", "extent_into_array_ref_bp"], ascending=[True, False, False])
    q3.to_csv(T / "addendum_chr13_chr22_q2q3_pat_chr13_junction_molecules.tsv", sep="\t", index=False)

    # =========================== hybrid-reference test (set L) ==================================
    ldf = read_alns(sorted(glob.glob(str(W / "aln/L_*.targets.aln"))))
    lmol = best_alts(ldf)
    rows4 = []
    jpos = hyb["HYB13"]["junction_pos"]
    for q, (b, alts) in lmol.items():
        c = b["ref_map"]
        if c not in ("HYB13", "HYB22c", "chr22_Hap1", "chr13_Hap1"):
            continue
        st = sites(b, tgtcum[c])
        if c.startswith("HYB"):
            pos = jpos
        elif c == "chr22_Hap1":
            pos = pts["chr22_Hap1_PJ1_to_blockB"]["pos"]
        else:
            pos = pts["chr13_Hap1_PJ_to_chr13prox"]["pos"]
        if not (b["ref_start_bp"] < pos < b["ref_end_bp"]):
            continue
        l, rr = st[st < pos], st[st > pos]
        nonhyb = [x for x in alts if not x["ref_map"].startswith("HYB")]
        gwb = mol.get(q, (None, None))[0]
        rows4.append({"molecule": q, "best_target_contig": c, "junction_tested": pos, "aligned_start": int(b["ref_start_bp"]), "aligned_end": int(b["ref_end_bp"]),
                      "spc_le_5.75_in_targets_run": b["score_per_inner_chunk"] <= S, "score": round(b["total_rescaled_score"], 2), "spc": round(b["score_per_inner_chunk"], 3),
                      "stage2_gw_best_tier": TIER_NAME[tier(gwb)] if gwb is not None else None,
                      "stage2_gw_best_m_score": round(gwb["m_score"], 2) if gwb is not None else None,
                      "left_sites": len(l), "left_reach_bp": int(pos - l.min()) if len(l) else 0,
                      "right_sites": len(rr), "right_reach_bp": int(rr.max() - pos) if len(rr) else 0,
                      "anchored_both_20kb3": cross_ok(st, pos, 20_000, 3), "anchored_both_50kb5": cross_ok(st, pos, 50_000, 5),
                      "covers_array1_27kb_IGS": (c.startswith("HYB") or c == "chr22_Hap1") and sum(1 for s0, e0 in IGS27 if b["ref_start_bp"] <= s0 and b["ref_end_bp"] >= e0),
                      "delta_best_non_hybrid_target": round(min(x["total_rescaled_score"] for x in nonhyb) - b["total_rescaled_score"], 2) if (c.startswith("HYB") and nonhyb) else None,
                      "top_alternatives": ";".join(f"{x['ref_map']}:{x['ref_start_bp']/1e6:.3f}-{x['ref_end_bp']/1e6:.3f}(+{x['total_rescaled_score']-b['total_rescaled_score']:.1f})" for x in alts[:4]),
                      "stage2_gw_best": f"{gwb['ref_map']}:{gwb['ref_start_bp']/1e6:.3f}-{gwb['ref_end_bp']/1e6:.3f} score {gwb['total_rescaled_score']:.1f}" if gwb is not None else None,
                      "hyb_minus_stage2_gw_best": round(b["total_rescaled_score"] - gwb["total_rescaled_score"], 2) if gwb is not None else None})
    h = pd.DataFrame(rows4)
    h.to_csv(T / "addendum_chr13_chr22_hybrid_test.tsv", sep="\t", index=False)

    # =========================== in-silico paralogy ==================================
    idf = read_alns([str(W / "aln/insilico.targets.aln")])
    rows5 = []
    for q, g in idf.sort_values("total_rescaled_score").groupby("query_map", sort=False):
        _, c, s0, e0 = q.rsplit("_", 3)[0], "_".join(q.split("_")[1:3]), int(q.split("_")[3]), int(q.split("_")[4])
        g = g.to_dict("records")
        self_ = [r for r in g if r["ref_map"] == c and r["ref_start_bp"] < e0 and r["ref_end_bp"] > s0]
        non = [r for r in g if not (r["ref_map"] == c and r["ref_start_bp"] < e0 and r["ref_end_bp"] > s0) and not r["ref_map"].startswith("HYB")]
        # collapse non-self to distinct loci
        loci, nn = [], []
        for r in non:
            if any(r["ref_map"] == lc and r["ref_start_bp"] < le and r["ref_end_bp"] > ls for lc, ls, le in loci):
                continue
            loci.append((r["ref_map"], r["ref_start_bp"], r["ref_end_bp"]))
            nn.append(r)
        sscore = self_[0]["total_rescaled_score"] if self_ else None
        rows5.append({"window": q, "contig": c, "start": s0, "end": e0, "self_score": round(sscore, 2) if sscore is not None else None,
                      "best_nonself": f"{nn[0]['ref_map']}:{nn[0]['ref_start_bp']/1e6:.3f}-{nn[0]['ref_end_bp']/1e6:.3f}" if nn else None,
                      "best_nonself_score": round(nn[0]["total_rescaled_score"], 2) if nn else None,
                      "best_nonself_spc": round(nn[0]["score_per_inner_chunk"], 3) if nn else None,
                      "nonself_minus_self": round(nn[0]["total_rescaled_score"] - sscore, 2) if (nn and sscore is not None) else None,
                      "n_nonself_loci_within_10_of_self": sum(1 for r in nn if sscore is not None and r["total_rescaled_score"] - sscore <= 10),
                      "next_nonself": ";".join(f"{r['ref_map']}:{r['ref_start_bp']/1e6:.3f}(+{r['total_rescaled_score']-(sscore or 0):.1f})" for r in nn[1:4])})
    ip = pd.DataFrame(rows5).sort_values(["contig", "start"])
    ip.to_csv(T / "addendum_chr13_chr22_insilico_paralogy.tsv", sep="\t", index=False)

    # =========================== summary ==================================
    q1m = q1[q1.in_main_PJ_set_10]
    def cpt(label_contains, col="crossing_accepted"):
        x = cc[cc.label == label_contains]
        return int(x[col].iloc[0]) if len(x) else None
    prof_tab = pd.read_csv(T / "addendum_chr13_chr22_pj_offset_profile_wide.tsv", sep="\t").set_index("array_id")
    out = {
        "threshold": {"spc": S, "m_score": M, "unique_delta": DELTA},
        "stage2_candidate_molecules": parts, "stage2_molecules_with_alignments": len(mol),
        "q1": {
            "main_PJ_set_n": int(len(q1m)), "main_PJ_set_unique": int(q1m.unique_delta3.sum()),
            "main_PJ_aligned_end_range": [int(q1m.aligned_end.min()), int(q1m.aligned_end.max())],
            "main_PJ_last_site_max": int(q1m.last_site.max()),
            "main_PJ_pj_reach_range_bp": [int(q1m.pj_reach_from_4228_bp.min()), int(q1m.pj_reach_from_4228_bp.max())],
            "main_PJ_covering_4228_4445": int(q1m.aligned_span_covers_4228_4445.sum()),
            "main_PJ_anchored_beyond_4445_20kb3": int(q1m.beyond_anchor_20kb3.sum()),
            "main_PJ_crossing_and_anchored_both_20kb3": int(q1m.crosses_and_anchored_both_20kb3.sum()),
            "main_PJ_crossing_and_anchored_both_50kb5": int(q1m.crosses_and_anchored_both_50kb5.sum()),
            "main_PJ_array_anchor_20kb3": int(q1m.array_anchor_20kb3.sum()), "main_PJ_array_anchor_50kb5": int(q1m.array_anchor_50kb5.sum()),
            "main_PJ_covering_both_27kb_IGS": int((q1m.covers_27kb_IGS_units == 2).sum()),
            "all_accepted_in_table": int(q1.accepted.sum()),
            "all_accepted_anchored_beyond_4445_20kb3": int((q1.accepted & q1.beyond_anchor_20kb3).sum()),
            "all_accepted_crossing_and_anchored_both_20kb3": int((q1.accepted & q1.crosses_and_anchored_both_20kb3).sum()),
        },
        "q1_tiers": {f"{tn}": {"n": int((q1.tier == tn).sum()),
                                 **{c: int(((q1.tier == tn) & q1[c]).sum()) for c in q1.columns if c.startswith("crosses_")}}
                     for tn in ("accepted", "m<=-8", "spc_only")},
        "crossing_PJ_tail_equivalent_sites": {k: {m: cpt(k, m) for m in ("crossing_accepted", "crossing_unique", "crossing_m8", "crossing_spc_only", "crossing_spc_only_unique", "crossing_any_accepted_record", "decoy_crossing_spc_only")} for k in pts},
        "decoys_total": n_decoys, "decoys_best_on_acro_spc_le_5.75": len(dec),
        "decoy_crossing_spc_only_max_over_all_points": int(cc.decoy_crossing_spc_only.max()),
        "crossing_at_array_end_plus_150kb": {a: int(prof_tab.loc[a, "crossing_accepted@+150kb"]) for a in prof_tab.index},
        "crossing_at_array_end_plus_200kb": {a: int(prof_tab.loc[a, "crossing_accepted@+200kb"]) for a in prof_tab.index},
        "hybrid_test": {
            "set_L_molecules": len(lmol),
            "best_on_HYB_crossing_junction_anchored_20kb3": int(((h.best_target_contig.str.startswith("HYB")) & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"]).sum()) if len(h) else 0,
            "best_on_HYB_crossing_junction_anchored_20kb3_margin_ge3": int(((h.best_target_contig.str.startswith("HYB")) & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"] & (h.delta_best_non_hybrid_target >= 3)).sum()) if len(h) else 0,
            "best_on_HYB_crossing_anchored_20kb3_margin_ge3_and_better_than_stage2_gw_best": int(((h.best_target_contig.str.startswith("HYB")) & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"] & (h.delta_best_non_hybrid_target >= 3) & (h.hyb_minus_stage2_gw_best < 0)).sum()) if len(h) else 0,
            "best_on_chr22_Hap1_crossing_4442_anchored_20kb3_stage2_same_best": int(((h.best_target_contig == "chr22_Hap1") & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"] & (h.hyb_minus_stage2_gw_best <= 0.001)).sum()) if len(h) else 0,
            "best_on_chr13_Hap1_crossing_3123_anchored_20kb3_stage2_same_best": int(((h.best_target_contig == "chr13_Hap1") & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"] & (h.hyb_minus_stage2_gw_best <= 0.001)).sum()) if len(h) else 0,
            "best_on_chr22_Hap1_crossing_4442_anchored_20kb3": int(((h.best_target_contig == "chr22_Hap1") & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"]).sum()) if len(h) else 0,
            "best_on_chr13_Hap1_crossing_3123_anchored_20kb3": int(((h.best_target_contig == "chr13_Hap1") & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"]).sum()) if len(h) else 0,
        },
    }
    (T / "addendum_chr13_chr22_summary.json").write_text(json.dumps(out, indent=2, default=int) + "\n")
    print(json.dumps(out, indent=2, default=int))


if __name__ == "__main__":
    main()
