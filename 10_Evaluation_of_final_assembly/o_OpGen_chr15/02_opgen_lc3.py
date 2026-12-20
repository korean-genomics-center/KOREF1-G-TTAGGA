#!/usr/bin/env python3
"""32 / KI_P_LC3: OpGen (SpeI) single-molecule evidence for chr15_Hap1:0-2,395,397 (paternal chr15 distal p-arm,
p-ter .. distal boundary of the first pat chr15 rDNA array), with the same metrics on all 10 acrocentric distal p-arms.

Adapted from 27_OpGen_rDNA_Validation/scripts/07_chr13_chr22_check.py and 09_addendum_igs_and_family_depth.py
(logic copied; analysis 27 is read-only). Inputs:
  27 work/b2_gw/aln/*.gw.aln       stage-2 genome-wide diploid maligner_dp alignments (parts signature, b1_extra,
                                   acro_extra; up to 30 alignments per molecule). acro_extra makes the set of molecules
                                   whose accepted best placement lies in an acrocentric p-arm window complete.
  27 work/decoy/aln/*.gw.aln       3,000 fragment-order-shuffled decoys aligned the same way
  32 work/targeted/aln/D_*.<contig>.aln   every molecule touching any distal p-arm, re-aligned to each of the 10
                                   acrocentric windows separately -> per-contig best scores -> exact margins
  32 work/targeted/aln/insilico.<contig>.aln   in-silico 350 kb windows of all distal p-arms vs each contig (map paralogy)
Rules (same as 27): accepted (tier 1) = spc <= 5.75 and m_score <= -12 (0.93% of decoys genome-wide);
tier 2 = spc <= 5.75 and m <= -8 (5.7%); tier 3 = spc <= 5.75 only (10.4%).
unique_gw = no other distinct locus within 3.0 in the genome-wide top-30;
unique_exact = unique_gw and no other acrocentric contig / non-overlapping locus within 3.0 in the per-contig runs.
crossing a point = >= 3 matched sites and >= 20 kb on each side in the best placement (strict anchor >= 5 / 50 kb).
DJ junction molecule = accepted best placement anchored in the distal flank (>= 20 kb, >= 3 sites) with >= 2 matched
sites inside the first array (27 junction rule).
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
T = D / "results/tables"
W = D / "work/targeted"
ARRAYS = P1 / "26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv"
DELTA = 3.0
LC3 = ("chr15_Hap1", 0, 2_395_397)
ACRO = [f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)]
TIER_NAME = {0: "none(spc>5.75)", 1: "accepted", 2: "m<=-8", 3: "spc_only"}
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


def read_alns(paths, cols=COLS):
    fs = [f for f in paths if Path(f).exists() and Path(f).stat().st_size > 0]
    return pd.concat([pd.read_csv(f, sep="\t", usecols=cols) for f in fs], ignore_index=True)


def chunks(row):
    return [tuple(int(x) for x in c.split(",")) for c in row["chunk_string"].strip(";").split(";")]


def sites(row, refcum):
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


def cross_ok(st, pos, bp, n):
    l, r = st[st < pos], st[st > pos]
    return len(l) >= n and len(r) >= n and pos - l.min() >= bp and r.max() - pos >= bp


def wtsv(df, name):
    df.to_csv(T / name, sep="\t", index=False)


def main():
    summ27 = json.load(open(D27 / "results/tables/opgen_rdna_summary.json"))
    S, M = summ27["threshold"]["max_score_per_inner_chunk"], summ27["threshold"]["max_m_score"]
    refcum = read_maps(D27 / "work/refmap/diploid.SpeI.smooth1k.maligner.maps", keep=set(ACRO))
    a0, arr_end = {}, {}
    for a in csv.DictReader(open(ARRAYS), delimiter="\t"):
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        if int(a["start"]) < a0.get(c, 10**12):
            a0[c], arr_end[c] = int(a["start"]), int(a["end"])

    def tier(r):
        if r["score_per_inner_chunk"] > S:
            return 0
        return 1 if r["m_score"] <= M else (2 if r["m_score"] <= -8.0 else 3)

    # ---------------- genome-wide stage-2 best placements
    df = read_alns(sorted(glob.glob(str(D27 / "work/b2_gw/aln/*.gw.aln"))))
    mol = best_alts(df)
    del df
    qlen = {}
    with open(D27 / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps") as fh:
        for line in fh:
            p = line.split("\t", 3)
            if p[0] in mol:
                qlen[p[0]] = int(p[1])

    # ---------------- per-contig exact scores (targeted runs)
    pcols = ["query_map", "ref_map", "ref_start_bp", "ref_end_bp", "total_rescaled_score", "score_per_inner_chunk", "m_score"]
    pdf = read_alns(sorted(glob.glob(str(W / "aln/D_*.aln"))), pcols).sort_values("total_rescaled_score")
    pc = {}   # q -> contig -> list of (score, s, e) sorted
    for r in pdf.itertuples(index=False):
        pc.setdefault(r.query_map, {}).setdefault(r.ref_map, []).append((r.total_rescaled_score, r.ref_start_bp, r.ref_end_bp))
    del pdf

    def exact_margin(q, b):
        """min score difference to any other acrocentric locus (other contig, or same contig non-overlapping) from the
        per-contig runs; and the contig of that locus"""
        best = (None, None)
        for c, lst in pc.get(q, {}).items():
            for sc, s, e in lst:
                if c == b["ref_map"] and s < b["ref_end_bp"] and e > b["ref_start_bp"]:
                    continue
                d = sc - b["total_rescaled_score"]
                if best[0] is None or d < best[0]:
                    best = (d, f"{c}:{s/1e6:.3f}-{e/1e6:.3f}")
                break          # list is score-sorted: first non-self record is this contig's best alternative
        return best

    def per_contig_delta(q, b, c):
        lst = [x for x in pc.get(q, {}).get(c, []) if not (c == b["ref_map"] and x[1] < b["ref_end_bp"] and x[2] > b["ref_start_bp"])]
        return round(lst[0][0] - b["total_rescaled_score"], 2) if lst else None

    acc = {}
    for q, (b, alts) in mol.items():
        if b["ref_map"] not in ACRO or tier(b) == 0:
            continue
        st = sites(b, refcum[b["ref_map"]])
        ugw = not any(r["total_rescaled_score"] - b["total_rescaled_score"] <= DELTA for r in alts)
        em, eloc = exact_margin(q, b)
        has_pc = q in pc
        uex = ugw and (em is None or em > DELTA) if has_pc else None
        acc[q] = {"contig": b["ref_map"], "s": b["ref_start_bp"], "e": b["ref_end_bp"], "st": st, "tier": tier(b),
                  "ugw": ugw, "uex": uex, "em": em, "eloc": eloc, "b": b, "alts": alts}
    n_no_pc = sum(1 for v in acc.values() if v["uex"] is None and v["s"] < a0[v["contig"]] + 100_000)

    # ---------------- decoys
    ddf = read_alns(sorted(glob.glob(str(D27 / "work/decoy/aln/*.gw.aln"))))
    dec = []
    for q, (b, alts) in best_alts(ddf).items():
        if b["ref_map"] in ACRO and tier(b) > 0:
            dec.append((b["ref_map"], b["ref_start_bp"], b["ref_end_bp"], sites(b, refcum[b["ref_map"]])))
    del ddf

    def crossing(contig, pos, bp=20_000, n=3):
        k = dict.fromkeys(["t1", "u1", "x1", "t2", "t3", "u3", "x3"], 0)
        for v in acc.values():
            if v["contig"] == contig and v["s"] < pos < v["e"] and cross_ok(v["st"], pos, bp, n):
                t = v["tier"]
                if t == 1:
                    k["t1"] += 1; k["u1"] += v["ugw"]; k["x1"] += bool(v["uex"])
                if t <= 2:
                    k["t2"] += 1
                k["t3"] += 1; k["u3"] += v["ugw"]; k["x3"] += bool(v["uex"])
        k["decoy"] = sum(1 for c, s0, e0, st in dec if c == contig and s0 < pos < e0 and cross_ok(st, pos, bp, n))
        return k

    def nsites(contig, lo, hi):
        x = refcum[contig]
        return int(((x > lo) & (x < hi)).sum())

    # ---------------- crossing profile on every distal p-arm (50 kb grid; 25 kb on chr15_Hap1) + DJ offsets
    rows = []
    for c in ACRO:
        step = 25_000 if c == LC3[0] else 50_000
        pts = set(range(step, a0[c] - 25_000 + 1, step)) | {a0[c] - o for o in (300_000, 200_000, 150_000, 100_000, 50_000, 25_000)} | {a0[c]}
        pts |= {a0[c] + o for o in (25_000, 50_000, 100_000)}
        for p in sorted(pts):
            k, k5 = crossing(c, p), crossing(c, p, 50_000, 5)
            rows.append({"contig": c, "parent": "pat" if c.endswith("Hap1") else "mat", "pos": p, "offset_from_DJ_bp": p - a0[c],
                         "point_type": "DJ_boundary" if p == a0[c] else ("in_array" if p > a0[c] else "distal_arm"),
                         "ref_sites_pos-100kb_pos": nsites(c, p - 100_000, p), "ref_sites_pos_pos+100kb": nsites(c, p, p + 100_000),
                         "crossing_accepted": k["t1"], "crossing_accepted_unique_gw": k["u1"], "crossing_accepted_unique_exact": k["x1"],
                         "crossing_m8": k["t2"], "crossing_spc_only": k["t3"], "crossing_spc_only_unique_gw": k["u3"],
                         "crossing_spc_only_unique_exact": k["x3"],
                         "crossing_accepted_50kb5": k5["t1"], "crossing_accepted_unique_exact_50kb5": k5["x1"],
                         "decoy_crossing_spc_only": k["decoy"]})
    cp = pd.DataFrame(rows)
    wtsv(cp, "opgen_lc3_crossing_profile.tsv")

    # ---------------- per-arm summary
    arm = []
    for c in ACRO:
        g = cp[(cp.contig == c) & (cp.point_type == "distal_arm") & (cp.pos % 50_000 == 0) & (cp.offset_from_DJ_bp <= -50_000)].sort_values("pos")
        dj = cp[(cp.contig == c) & (cp.point_type == "DJ_boundary")].iloc[0]
        run = 0
        for v in g.crossing_accepted_unique_exact.values[::-1]:
            if v >= 1:
                run += 1
            else:
                break
        arm.append({"contig": c, "parent": "pat" if c.endswith("Hap1") else "mat", "distal_len_bp": a0[c], "n_points_50kb": len(g),
                    "median_crossing_accepted": float(g.crossing_accepted.median()),
                    "median_crossing_unique_exact": float(g.crossing_accepted_unique_exact.median()),
                    "frac_points_accepted_ge1": round(float((g.crossing_accepted >= 1).mean()), 3),
                    "frac_points_unique_exact_ge1": round(float((g.crossing_accepted_unique_exact >= 1).mean()), 3),
                    "points_0_unique_exact": int((g.crossing_accepted_unique_exact == 0).sum()),
                    "unique_exact_contiguous_from_DJ_kb": run * 50,
                    "DJ_crossing_accepted": int(dj.crossing_accepted), "DJ_crossing_unique_gw": int(dj.crossing_accepted_unique_gw),
                    "DJ_crossing_unique_exact": int(dj.crossing_accepted_unique_exact),
                    "DJ_crossing_unique_exact_50kb5": int(dj.crossing_accepted_unique_exact_50kb5),
                    "DJ_crossing_spc_only": int(dj.crossing_spc_only), "DJ_decoy": int(dj.decoy_crossing_spc_only)})
    armdf = pd.DataFrame(arm)

    # ---------------- distal p-arm depth (100 kb bins, matched-site span of best placements)
    rows2, rowsb = [], []
    for c in ACRO:
        bins = np.arange(0, a0[c] + 100_000, 100_000); bins[-1] = a0[c]
        nb = len(bins) - 1
        dacc, dug, dux = np.zeros(nb), np.zeros(nb), np.zeros(nb)
        for v in acc.values():
            if v["contig"] != c or v["s"] >= a0[c] or len(v["st"]) < 2 or v["tier"] != 1:
                continue
            for i in range(nb):
                w = max(0, min(v["st"][-1], bins[i + 1]) - max(v["st"][0], bins[i])) / (bins[i + 1] - bins[i])
                dacc[i] += w; dug[i] += w * v["ugw"]; dux[i] += w * bool(v["uex"])
        ns = np.array([nsites(c, bins[i], bins[i + 1]) for i in range(nb)])
        inf = ns / ((bins[1:] - bins[:-1]) / 100_000) >= 5
        for i in range(nb):
            rowsb.append({"contig": c, "bin_start": int(bins[i]), "bin_end": int(bins[i + 1]), "ref_sites": int(ns[i]), "informative": bool(inf[i]),
                          "depth_accepted": round(dacc[i], 2), "depth_unique_gw": round(dug[i], 2), "depth_unique_exact": round(dux[i], 2)})
        rows2.append({"contig": c, "informative_bins": int(inf.sum()),
                      "mean_depth_accepted_informative": round(dacc[inf].mean(), 2),
                      "mean_depth_unique_gw_informative": round(dug[inf].mean(), 2),
                      "mean_depth_unique_exact_informative": round(dux[inf].mean(), 2),
                      "frac_informative_bins_unique_exact_ge1": round(float((dux[inf] >= 1).mean()), 3)})
    depth = pd.DataFrame(rows2)
    binsdf = pd.DataFrame(rowsb)
    wtsv(binsdf, "opgen_lc3_distal_arm_depth_bins.tsv")
    armdf = armdf.merge(depth, on="contig")

    # ---------------- DJ junction molecules (all arms) with exact margins
    jrows = []
    for q, v in acc.items():
        c = v["contig"]
        if v["tier"] != 1 or not (v["s"] < a0[c] < v["e"]):
            continue
        st = v["st"]
        dist = st[st < a0[c]]
        inarr = st[(st >= a0[c]) & (st <= arr_end[c])]
        reach = int(a0[c] - dist.min()) if len(dist) else 0
        if not (len(dist) >= 3 and reach >= 20_000 and len(inarr) >= 2):
            continue
        b = v["b"]
        jrows.append({"contig": c, "molecule": q, "unique_gw": v["ugw"], "unique_exact": bool(v["uex"]),
                      "exact_margin": None if v["em"] is None else round(v["em"], 2), "exact_best_alt_locus": v["eloc"],
                      "aligned_start": int(v["s"]), "aligned_end": int(v["e"]), "mol_len_bp": qlen.get(q),
                      "distal_sites": len(dist), "distal_reach_bp": reach, "anchor_50kb5": bool(len(dist) >= 5 and reach >= 50_000),
                      "array_sites": len(inarr), "array_reach_bp": int(inarr.max() - a0[c]),
                      "score": round(b["total_rescaled_score"], 2), "spc": round(b["score_per_inner_chunk"], 3), "m_score": round(b["m_score"], 2),
                      **{f"d_{x}": per_contig_delta(q, b, x) for x in ACRO}})
    jdf = pd.DataFrame(jrows).sort_values(["contig", "unique_exact", "distal_reach_bp"], ascending=[True, False, False])
    wtsv(jdf, "opgen_lc3_DJ_junction_molecules_all_arms.tsv")
    jsum = jdf.groupby("contig").agg(DJ_junction_n=("molecule", "size"), DJ_junction_unique_gw=("unique_gw", "sum"),
                                     DJ_junction_unique_exact=("unique_exact", "sum"),
                                     DJ_junction_unique_exact_anchor50kb5=("anchor_50kb5", lambda x: int((x & jdf.loc[x.index, "unique_exact"]).sum())),
                                     DJ_junction_max_distal_reach_unique_exact_bp=("distal_reach_bp", lambda x: int(x[jdf.loc[x.index, "unique_exact"]].max()) if jdf.loc[x.index, "unique_exact"].any() else 0)
                                     ).reset_index()
    armdf = armdf.merge(jsum, on="contig", how="left").fillna({"DJ_junction_n": 0, "DJ_junction_unique_gw": 0, "DJ_junction_unique_exact": 0})

    # ---------------- molecules best-placed in LC3 (all tiers)
    c, s0, e0 = LC3
    lrows = []
    for q, v in acc.items():
        if v["contig"] != c or not (v["s"] < e0 + 100_000 and v["e"] > s0):
            continue
        st = v["st"]; b = v["b"]
        ins = st[st < e0]
        lrows.append({"molecule": q, "tier": TIER_NAME[v["tier"]], "unique_gw": v["ugw"], "unique_exact": v["uex"],
                      "exact_margin": None if v["em"] is None else round(v["em"], 2), "exact_best_alt_locus": v["eloc"],
                      "aligned_start": int(v["s"]), "aligned_end": int(v["e"]), "mol_len_bp": qlen.get(q),
                      "sites_in_LC3": len(ins), "LC3_site_extent_bp": int(ins.max() - ins.min()) if len(ins) > 1 else 0,
                      "sites_in_array": int((st >= e0).sum()),
                      "crosses_DJ_20kb3": cross_ok(st, e0, 20_000, 3), "crosses_DJ_50kb5": cross_ok(st, e0, 50_000, 5),
                      "score": round(b["total_rescaled_score"], 2), "spc": round(b["score_per_inner_chunk"], 3), "m_score": round(b["m_score"], 2),
                      **{f"d_{x}": per_contig_delta(q, b, x) for x in ACRO}})
    ldf = pd.DataFrame(lrows).sort_values("aligned_start")
    wtsv(ldf, "opgen_lc3_molecules.tsv")

    # ---------------- in-silico map paralogy (all distal p-arms)
    idf = read_alns(sorted(glob.glob(str(W / "aln/insilico.*.aln"))), ["query_map", "ref_map", "ref_start_bp", "ref_end_bp", "total_rescaled_score", "score_per_inner_chunk"])
    prow = []
    for q, g in idf.sort_values("total_rescaled_score").groupby("query_map", sort=False):
        parts = q.split("_")
        cc, ws, we = parts[1] + "_" + parts[2], int(parts[3]), int(parts[4])
        g = g.to_dict("records")
        self_ = [r for r in g if r["ref_map"] == cc and r["ref_start_bp"] < we and r["ref_end_bp"] > ws]
        non = [r for r in g if not (r["ref_map"] == cc and r["ref_start_bp"] < we and r["ref_end_bp"] > ws)]
        loci, nn = [], []
        for r in non:
            if any(r["ref_map"] == lc and r["ref_start_bp"] < le and r["ref_end_bp"] > ls for lc, ls, le in loci):
                continue
            loci.append((r["ref_map"], r["ref_start_bp"], r["ref_end_bp"])); nn.append(r)
        ss = self_[0]["total_rescaled_score"] if self_ else None
        prow.append({"contig": cc, "start": ws, "end": we, "self_score": None if ss is None else round(ss, 2),
                     "best_nonself": f"{nn[0]['ref_map']}:{nn[0]['ref_start_bp']/1e6:.3f}-{nn[0]['ref_end_bp']/1e6:.3f}" if nn else None,
                     "nonself_minus_self": round(nn[0]["total_rescaled_score"] - ss, 2) if (nn and ss is not None) else None,
                     "n_nonself_loci_within_3": sum(1 for r in nn if ss is not None and r["total_rescaled_score"] - ss <= 3),
                     "nonself_loci_within_3": ";".join(f"{r['ref_map']}:{r['ref_start_bp']/1e6:.3f}-{r['ref_end_bp']/1e6:.3f}(+{r['total_rescaled_score']-ss:.1f})"
                                                       for r in nn if ss is not None and r["total_rescaled_score"] - ss <= 3),
                     "next_nonself": ";".join(f"{r['ref_map']}:{r['ref_start_bp']/1e6:.3f}(+{r['total_rescaled_score']-(ss or 0):.1f})" for r in nn[1:4])})
    par = pd.DataFrame(prow).sort_values(["contig", "start"])
    wtsv(par, "opgen_lc3_insilico_paralogy_all_arms.tsv")
    pa = par.groupby("contig").agg(insilico_windows=("start", "size"),
                                   frac_windows_nonself_within_1=("nonself_minus_self", lambda x: round(float((x <= 1).mean()), 3)),
                                   frac_windows_nonself_within_3=("nonself_minus_self", lambda x: round(float((x <= 3).mean()), 3)),
                                   median_nonself_minus_self=("nonself_minus_self", "median")).reset_index()
    armdf = armdf.merge(pa, on="contig", how="left")
    wtsv(armdf, "opgen_lc3_distal_arm_summary.tsv")

    # ---------------- paralog-family depth for chr15_Hap1 windows (inferred copy number)
    # single-copy reference: median accepted depth over informative 100 kb bins of distal arms whose in-silico windows
    # are map-unique (no non-self locus within 3 for >= 80% of windows)
    uniq_arms = list(pa[pa.frac_windows_nonself_within_3 <= 0.2].contig)
    ref_depth = float(binsdf[binsdf.contig.isin(uniq_arms) & binsdf.informative].depth_accepted.median()) if uniq_arms else float("nan")

    def mean_depth(contig, lo, hi):
        tot = 0.0
        for v in acc.values():
            if v["contig"] != contig or v["tier"] != 1 or len(v["st"]) < 2:
                continue
            tot += max(0, min(v["st"][-1], hi) - max(v["st"][0], lo))
        return tot / (hi - lo)

    frows = []
    for r in par[par.contig == c].itertuples():
        loci = [(c, r.start, r.end)]
        if isinstance(r.nonself_loci_within_3, str) and r.nonself_loci_within_3:
            for tok in r.nonself_loci_within_3.split(";"):
                cc, se = tok.split(":")
                s_, e_ = se.split("(")[0].split("-")
                loci.append((cc, int(float(s_) * 1e6), int(float(e_) * 1e6)))
        ds = [mean_depth(*l) for l in loci]
        frows.append({"window_start": r.start, "window_end": r.end, "self_depth_accepted": round(ds[0], 2),
                      "paralog_loci_within_3": len(loci) - 1, "loci": ";".join(f"{a}:{b/1e6:.2f}-{e/1e6:.2f}={d:.1f}" for (a, b, e), d in zip(loci, ds)),
                      "family_depth_sum": round(sum(ds), 2), "single_copy_ref_depth": round(ref_depth, 2),
                      "copies_implied": round(sum(ds) / ref_depth, 2) if ref_depth == ref_depth else None, "copies_assembled": len(loci)})
    fam = pd.DataFrame(frows)
    wtsv(fam, "opgen_lc3_paralog_family_depth.tsv")

    # ---------------- summary
    lc = cp[(cp.contig == c) & (cp.point_type == "distal_arm")]
    dj = cp[(cp.contig == c) & (cp.point_type == "DJ_boundary")].iloc[0]
    acc_l = ldf[ldf.tier == "accepted"]
    out = {
        "interval": {"contig": c, "start": s0, "end": e0, "label": "KI_P_LC3"},
        "threshold": {"spc": S, "m_score": M, "unique_delta": DELTA},
        "stage2_molecules_with_alignments": len(mol),
        "molecules_best_on_acro_spc_le_5.75": len(acc),
        "acro_distal_molecules_without_per_contig_run": n_no_pc,
        "longest_opgen_molecule_bp": int(json.load(open(D27 / "work/molecules/opgen.all.smooth1k.summary.json"))["length_bp_max"]),
        "lc3": {
            "molecules_best_placed_any_tier": int(len(ldf)), "accepted": int(len(acc_l)),
            "accepted_unique_gw": int(acc_l.unique_gw.sum()), "accepted_unique_exact": int(acc_l.unique_exact.fillna(False).astype(bool).sum()),
            "max_single_molecule_site_extent_in_LC3_bp": int(ldf.LC3_site_extent_bp.max()) if len(ldf) else 0,
            "max_extent_accepted_unique_exact_bp": int(acc_l[acc_l.unique_exact.fillna(False).astype(bool)].LC3_site_extent_bp.max()) if acc_l.unique_exact.fillna(False).astype(bool).any() else 0,
            "molecules_spanning_whole_interval": int(((ldf.aligned_start <= s0 + 1000) & (ldf.aligned_end >= e0)).sum()),
            "points_25kb": int(len(lc)),
            "points_0_accepted": int((lc.crossing_accepted == 0).sum()),
            "points_0_unique_exact": int((lc.crossing_accepted_unique_exact == 0).sum()),
            "points_0_spc_only": int((lc.crossing_spc_only == 0).sum()),
            "median_crossing_accepted": float(lc.crossing_accepted.median()),
            "median_crossing_unique_exact": float(lc.crossing_accepted_unique_exact.median()),
            "DJ_boundary_crossing": {k: int(dj[k]) for k in ("crossing_accepted", "crossing_accepted_unique_gw", "crossing_accepted_unique_exact",
                                                            "crossing_accepted_50kb5", "crossing_accepted_unique_exact_50kb5", "crossing_spc_only", "decoy_crossing_spc_only")},
        },
        "single_copy_ref_depth": ref_depth, "single_copy_ref_arms": uniq_arms,
        "arm_summary": armdf.set_index("contig").to_dict(orient="index"),
    }
    (T / "opgen_lc3_summary.json").write_text(json.dumps(out, indent=2, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
    print(json.dumps(out, indent=2, default=lambda x: x.item() if hasattr(x, "item") else str(x)))


if __name__ == "__main__":
    main()
