#!/usr/bin/env python3
"""Per-array OpGen molecule support for the 11 canonical KOREF1 rDNA arrays.

Inputs
  work/b2_gw/aln/*.gw.aln     candidate molecules vs concatenated diploid SpeI map (46 contigs), maligner_dp,
                               up to 10 alignments per molecule (best + alternative placements)
  work/decoy/aln/*.gw.aln     3,000 fragment-order-shuffled molecules, same run -> acceptance threshold
  work/refmap/diploid.SpeI.smooth1k.maligner.maps
  work/molecules/opgen.all.SpeI.smooth1k.maligner.maps (query fragments, for molecule-side distances)
  work/signature/molecule_rdna_runs.tsv
  26 rdna_arrays.tsv (CenSat rDNA >= 50 kb; identical to 09)

Rules (same anchoring rule as 26 for consistency)
  accepted alignment : best placement of the molecule passes the decoy-calibrated threshold
                       (score_per_inner_chunk <= S and m_score <= M; decoy acceptance <= 1%)
  flank anchored     : >= 20 kb and >= 3 matched SpeI sites in the unique flank outside the array boundary
  junction support   : anchored flank + >= 2 matched sites inside the array (continuous alignment across boundary)
  spanning           : both flanks anchored in one alignment
  in-array extent    : boundary -> farthest matched site inside the array, for anchored molecules (lower bound)
  alternative place. : another alignment of the same molecule at a distinct locus scoring within DELTA of best
                       (classified: homologous haplotype / other acrocentric / non-acrocentric)

Outputs (results/tables)
  opgen_rdna_array_summary.tsv, opgen_rdna_junction_molecules.tsv, opgen_rdna_unit_digest.tsv,
  opgen_rdna_signature_summary.tsv, opgen_threshold_calibration.tsv, opgen_rdna_summary.json
"""
from __future__ import annotations

import argparse
import bisect
import csv
import glob
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
ARRAYS = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv")
UNIT_FASTA = Path("/path/to/conda/envs/ribotin/share/ribotin-1.5/rDNA_one_unit.fasta")
UNIT_BP = 44838
ACRO_RE = re.compile(r"^chr(13|14|15|21|22)_Hap[12]$")
T = D / "results/tables"


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchor-bp", type=int, default=20_000)
    ap.add_argument("--anchor-sites", type=int, default=3)
    ap.add_argument("--min-array-sites", type=int, default=2)
    ap.add_argument("--delta", type=float, default=3.0, help="score window for alternative placements (= 1 unmatched ref site)")
    ap.add_argument("--max-decoy-rate", type=float, default=0.01)
    return ap.parse_args()


def contig_name(hap, chrom):
    return chrom + ("_Hap1" if hap == "hap1" else "_Hap2")


def read_maps(path, keep=None):
    out = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if keep is not None and p[0] not in keep:
                continue
            fr = np.array([int(x) for x in p[3:]], dtype=np.int64)
            out[p[0]] = np.concatenate([[0], np.cumsum(fr)])
    return out


def read_alns(pattern):
    fs = sorted(glob.glob(pattern))
    cols = ["query_map", "ref_map", "is_forward", "query_start", "query_end", "ref_start", "ref_end",
            "ref_start_bp", "ref_end_bp", "num_matched_chunks", "query_misses", "ref_misses",
            "total_rescaled_score", "m_score", "query_scaling_factor", "num_interior_chunks",
            "score_per_inner_chunk", "chunk_string"]
    return pd.concat([pd.read_csv(f, sep="\t", usecols=cols) for f in fs if Path(f).stat().st_size > 0], ignore_index=True)


def best_and_alternatives(df, delta):
    """Per molecule: best row, plus alternative distinct loci within delta."""
    df = df.sort_values(["query_map", "total_rescaled_score"])
    res = {}
    for q, g in df.groupby("query_map", sort=False):
        rows = g.to_dict("records")
        b = rows[0]
        loci = [(b["ref_map"], b["ref_start_bp"], b["ref_end_bp"])]
        alts = []
        second = np.inf
        for r in rows[1:]:
            if any(r["ref_map"] == c and r["ref_start_bp"] < e and r["ref_end_bp"] > s for c, s, e in loci):
                continue
            loci.append((r["ref_map"], r["ref_start_bp"], r["ref_end_bp"]))
            d = r["total_rescaled_score"] - b["total_rescaled_score"]
            second = min(second, d)
            if d <= delta:
                alts.append(r)
        res[q] = (b, alts, second)
    return res


def calibrate(decoy_best, real_best, max_rate):
    """Grid over (spc, m_score) thresholds: maximise accepted real molecules s.t. decoy acceptance <= max_rate."""
    rows = []
    ds, dm = decoy_best["score_per_inner_chunk"].values, decoy_best["m_score"].values
    rs, rm = real_best["score_per_inner_chunk"].values, real_best["m_score"].values
    best = None
    for s in np.arange(2.0, 8.01, 0.25):
        for m in np.arange(-20.0, -3.99, 0.5):
            dr = np.mean((ds <= s) & (dm <= m))
            ra = int(np.sum((rs <= s) & (rm <= m)))
            rows.append({"max_spc": round(s, 2), "max_m_score": round(m, 1), "decoy_accept_rate": round(dr, 5), "candidates_accepted": ra})
            if dr <= max_rate and (best is None or ra > best[2]):
                best = (s, m, ra, dr)
    return best, pd.DataFrame(rows)


def matched_sites(row, refcum, qcum):
    """Matched SpeI sites (ref bp, query bp) = boundaries between consecutive aligned chunks."""
    ch = [tuple(int(x) for x in c.split(",")) for c in row["chunk_string"].strip(";").split(";")]
    fwd = row["is_forward"] == "F"
    ref_pos, q_pos = [], []
    for k in range(len(ch) - 1):
        qs, qe, _, rs, re_, _ = ch[k]
        ref_pos.append(int(refcum[re_]))
        q_pos.append(int(qcum[qe] if fwd else qcum[qs]))
    return np.array(ref_pos), np.array(q_pos)


def classify_alt(alt, b_contig):
    c = alt["ref_map"]
    chrom = c.split("_")[0]
    if c == b_contig:
        return "same_contig"
    if chrom == b_contig.split("_")[0]:
        return "homolog"
    if ACRO_RE.match(c):
        return "other_acro"
    return "non_acro"


def unit_digest():
    seq = "".join(l.strip() for l in open(UNIT_FASTA) if not l.startswith(">")).upper()
    sites = [m.start() + 1 for m in re.finditer("(?=ACTAGT)", seq)]   # cut after A (A^CTAGT), 1-based motif start
    L = len(seq)
    frs = [sites[i + 1] - sites[i] for i in range(len(sites) - 1)] + [L - sites[-1] + sites[0]]
    return L, sites, frs


def main():
    args = parse_args()
    T.mkdir(parents=True, exist_ok=True)
    arrays = list(csv.DictReader(open(ARRAYS), delimiter="\t"))
    contigs = {contig_name(a["hap"], a["chrom"]) for a in arrays}
    refcum = read_maps(D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps")

    # ---- 1. 45S unit digest and array / flank SpeI pattern
    L, sites, frs = unit_digest()
    dig = []
    for a in arrays:
        c = contig_name(a["hap"], a["chrom"])
        s, e = int(a["start"]), int(a["end"])
        cuts = refcum[c][1:-1]
        ins = cuts[(cuts >= s) & (cuts <= e)]
        fr = np.diff(ins)
        d_fl = cuts[(cuts >= s - 200_000) & (cuts < s)]
        p_fl = cuts[(cuts > e) & (cuts <= e + 200_000)]
        def per(x):
            v = [np.any(np.abs(x - (y + UNIT_BP)) <= 1500) for y in x if y + UNIT_BP + 1500 <= x[-1]] if len(x) > 1 else []
            return round(float(np.mean(v)), 3) if v else float("nan")
        small = fr[(fr >= 12_000) & (fr <= 15_000)]
        large = fr[(fr >= 22_000) & (fr <= 40_000)]
        dig.append({"array_id": a["array_id"], "parent": a["parent"], "chrom": a["chrom"], "length_bp": int(a["length"]),
                    "spei_sites_in_array": len(ins), "sites_per_100kb_array": round(len(ins) / (e - s) * 1e5, 2),
                    "sites_per_100kb_distal_200kb": round(len(d_fl) / 2, 2), "sites_per_100kb_proximal_200kb": round(len(p_fl) / 2, 2),
                    "frac_sites_with_partner_1unit_array": per(ins), "frac_sites_with_partner_1unit_distal": per(d_fl),
                    "frac_sites_with_partner_1unit_proximal": per(p_fl),
                    "n_13kb_frags": len(small), "median_13kb_frag": int(np.median(small)) if len(small) else None,
                    "n_IGS_frags": len(large), "IGS_frag_min": int(large.min()) if len(large) else None,
                    "IGS_frag_max": int(large.max()) if len(large) else None,
                    "approx_units": len(small)})
    pd.DataFrame(dig).to_csv(T / "opgen_rdna_unit_digest.tsv", sep="\t", index=False)

    # ---- 2. alignments, decoy calibration
    # main analysis = stage-2 parts "signature" + "b1_extra" (the addendum part "acro_extra" is used by 07 only)
    b2 = read_alns(str(D / "work/b2_gw/aln/[sb][i1]*.gw.aln"))
    dec = read_alns(str(D / "work/decoy/aln/*.gw.aln"))
    ba = best_and_alternatives(b2, args.delta)
    dba = best_and_alternatives(dec, args.delta)
    real_best = pd.DataFrame([v[0] for v in ba.values()])
    decoy_best = pd.DataFrame([v[0] for v in dba.values()])
    n_decoy_total = sum(1 for _ in open(D / "work/decoy/decoys.maps"))
    # decoys without any reported alignment count as rejected
    pad = n_decoy_total - len(decoy_best)
    if pad > 0:
        decoy_best = pd.concat([decoy_best, pd.DataFrame({"score_per_inner_chunk": [np.inf] * pad, "m_score": [np.inf] * pad})], ignore_index=True)
    thr, grid = calibrate(decoy_best, real_best, args.max_decoy_rate)
    grid.to_csv(T / "opgen_threshold_calibration.tsv", sep="\t", index=False)
    S, M = float(thr[0]), float(thr[1])

    sig = {r["molecule"]: r for r in csv.DictReader(open(D / "work/signature/molecule_rdna_runs.tsv"), delimiter="\t")}
    qcum = read_maps(D / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps", keep=set(ba))

    # ---- 3. per molecule x array evaluation of the best placement
    by_contig = defaultdict(list)
    for a in arrays:
        by_contig[contig_name(a["hap"], a["chrom"])].append(a)
    jrows = []
    for q, (b, alts, second) in ba.items():
        c = b["ref_map"]
        if c not in by_contig:
            continue
        accepted = b["score_per_inner_chunk"] <= S and b["m_score"] <= M
        rp, qp = matched_sites(b, refcum[c], qcum[q])
        order = np.argsort(rp)
        rp, qp = rp[order], qp[order]
        alt_classes = sorted({classify_alt(x, c) for x in alts})
        for a in by_contig[c]:
            s, e = int(a["start"]), int(a["end"])
            if not (b["ref_start_bp"] < e and b["ref_end_bp"] > s):
                continue
            dmask, imask, pmask = rp < s, (rp >= s) & (rp <= e), rp > e
            nd, ni, npx = int(dmask.sum()), int(imask.sum()), int(pmask.sum())
            reach_d = int(s - rp[dmask].min()) if nd else 0
            reach_p = int(rp[pmask].max() - e) if npx else 0
            anc_d = nd >= args.anchor_sites and reach_d >= args.anchor_bp
            anc_p = npx >= args.anchor_sites and reach_p >= args.anchor_bp
            ext_d = int(rp[imask].max() - s) if (ni and anc_d) else 0
            ext_p = int(e - rp[imask].min()) if (ni and anc_p) else 0
            # same extents measured on the molecule (rescaled): innermost flank site -> farthest array site,
            # minus the reference distance from that flank site to the array boundary
            sc = b["query_scaling_factor"]
            ext_d_mol = int(abs(qp[imask][-1] - qp[dmask][-1]) * sc - (s - rp[dmask][-1])) if (ni and anc_d) else 0
            ext_p_mol = int(abs(qp[pmask][0] - qp[imask][0]) * sc - (rp[pmask][0] - e)) if (ni and anc_p) else 0
            span = anc_d and anc_p
            mol_gap = ref_gap = None
            if span:
                ref_gap = int(rp[pmask].min() - rp[dmask].max())
                mol_gap = int(abs(qp[pmask][0] - qp[dmask][-1]) * b["query_scaling_factor"])
            alt_here = [x for x in alts]
            jrows.append({
                "array_id": a["array_id"], "parent": a["parent"], "chrom": a["chrom"], "molecule": q,
                "accepted": bool(accepted), "ref_contig": c, "orientation": b["is_forward"],
                "ref_start_bp": int(b["ref_start_bp"]), "ref_end_bp": int(b["ref_end_bp"]),
                "mol_len_bp": int(qcum[q][-1]), "score": b["total_rescaled_score"], "score_per_inner_chunk": b["score_per_inner_chunk"],
                "m_score": b["m_score"], "scaling": b["query_scaling_factor"], "matched_sites": int(len(rp)),
                "distal_sites": nd, "distal_reach_bp": reach_d, "array_sites": ni, "proximal_sites": npx, "proximal_reach_bp": reach_p,
                "anchored_distal": anc_d, "anchored_proximal": anc_p,
                "junction_distal": bool(anc_d and ni >= args.min_array_sites), "junction_proximal": bool(anc_p and ni >= args.min_array_sites),
                "spanning": bool(span), "extent_from_distal_bp": ext_d, "extent_from_proximal_bp": ext_p,
                "extent_from_distal_mol_bp": ext_d_mol, "extent_from_proximal_mol_bp": ext_p_mol,
                "spanning_ref_gap_bp": ref_gap, "spanning_mol_gap_bp": mol_gap,
                "delta_second_locus": round(float(second), 3) if np.isfinite(second) else None,
                "n_alt_within_delta": len(alt_here), "alt_classes": ",".join(alt_classes) or "none",
                "alt_loci": ";".join(f"{x['ref_map']}:{int(x['ref_start_bp'])}-{int(x['ref_end_bp'])}(+{x['total_rescaled_score'] - b['total_rescaled_score']:.2f})" for x in alt_here),
                "sig_units": int(sig[q]["units"]) if q in sig else 0,
            })
    J = pd.DataFrame(jrows)
    J.to_csv(T / "opgen_rdna_array_molecules_all.tsv.gz", sep="\t", index=False, compression="gzip")
    JA = J[J.accepted]
    jm = JA[JA.junction_distal | JA.junction_proximal | JA.spanning].copy()
    jm.to_csv(T / "opgen_rdna_junction_molecules.tsv", sep="\t", index=False)

    # ---- 4. per-array summary
    srows = []
    for a in arrays:
        g = JA[JA.array_id == a["array_id"]]
        gd = g[g.junction_distal]
        gp = g[g.junction_proximal]
        def uniq(x):
            return x[x.alt_classes == "none"]
        def hapcons(x):
            return x[~x.alt_classes.str.contains("homolog")]
        ext = sorted(list(gd.extent_from_distal_bp) + list(gp.extent_from_proximal_bp), reverse=True)
        ext_u = sorted(list(uniq(gd).extent_from_distal_bp) + list(uniq(gp).extent_from_proximal_bp), reverse=True)
        sp = g[g.spanning]
        L_ = int(a["length"])
        # sensitivity: stricter anchoring (>= 50 kb and >= 5 matched sites in the flank)
        gd_s = gd[(gd.distal_reach_bp >= 50_000) & (gd.distal_sites >= 5)]
        gp_s = gp[(gp.proximal_reach_bp >= 50_000) & (gp.proximal_sites >= 5)]
        sp_s = sp[(sp.distal_reach_bp >= 50_000) & (sp.distal_sites >= 5) & (sp.proximal_reach_bp >= 50_000) & (sp.proximal_sites >= 5)]
        srows.append({
            "array_id": a["array_id"], "parent": a["parent"], "hap": a["hap"], "chrom": a["chrom"],
            "start": int(a["start"]), "end": int(a["end"]), "assembled_length_bp": L_,
            "molecules_best_placed_overlapping": len(g),
            "molecules_best_placed_inside_only": int(((g.distal_sites == 0) & (g.proximal_sites == 0)).sum()),
            "junction_distal_n": len(gd), "junction_distal_unique_n": len(uniq(gd)), "junction_distal_hap_consistent_n": len(hapcons(gd)),
            "junction_proximal_n": len(gp), "junction_proximal_unique_n": len(uniq(gp)), "junction_proximal_hap_consistent_n": len(hapcons(gp)),
            "spanning_n": len(sp), "spanning_unique_n": len(uniq(sp)),
            "junction_distal_strict50kb5_n": len(gd_s), "junction_proximal_strict50kb5_n": len(gp_s), "spanning_strict50kb5_n": len(sp_s),
            "spanning_molecules": ";".join(f"{r.molecule}(mol_gap={r.spanning_mol_gap_bp},ref_gap={r.spanning_ref_gap_bp},alt={r.alt_classes})" for r in sp.itertuples()),
            "lower_bound_bp_max1": ext[0] if ext else 0,
            "lower_bound_bp_2nd": ext[1] if len(ext) > 1 else 0,
            "lower_bound_bp_unique_max1": ext_u[0] if ext_u else 0,
            "lower_bound_units_max1": round((ext[0] if ext else 0) / UNIT_BP, 1),
            "lower_bound_units_unique_max1": round((ext_u[0] if ext_u else 0) / UNIT_BP, 1),
            "lower_bound_unique_frac_of_assembled": round((ext_u[0] if ext_u else 0) / L_, 3),
            "spanning_median_mol_minus_ref_gap_bp": int(np.median(sp.spanning_mol_gap_bp - sp.spanning_ref_gap_bp)) if len(sp) else None,
            "spanning_mol_gap_range_bp": f"{int(sp.spanning_mol_gap_bp.min())}-{int(sp.spanning_mol_gap_bp.max())}" if len(sp) else "",
            "spanning_ref_gap_range_bp": f"{int(sp.spanning_ref_gap_bp.min())}-{int(sp.spanning_ref_gap_bp.max())}" if len(sp) else "",
            "lower_bound_frac_of_assembled": round((ext[0] if ext else 0) / L_, 3),
            "lower_bound_mol_bp_max1": int(max(list(gd.extent_from_distal_mol_bp) + list(gp.extent_from_proximal_mol_bp) + [0])),
            "max_extent_from_distal_bp": int(gd.extent_from_distal_bp.max()) if len(gd) else 0,
            "max_extent_from_proximal_bp": int(gp.extent_from_proximal_bp.max()) if len(gp) else 0,
        })
    S_ = pd.DataFrame(srows)
    S_.to_csv(T / "opgen_rdna_array_summary.tsv", sep="\t", index=False)

    # ---- 5. signature summary (alignment-free)
    sg = pd.read_csv(D / "work/signature/molecule_rdna_runs.tsv", sep="\t")
    ss = json.load(open(D / "work/signature/signature_summary.json"))
    rows = []
    for k in (2, 4, 6, 8):
        x = sg[sg.units >= k]
        rows.append({"min_units": k, "molecules": len(x),
                     "with_nonrDNA_one_side_ge50kb": int(((x.left_bp >= 50_000) ^ (x.right_bp >= 50_000)).sum()),
                     "with_nonrDNA_both_sides_ge50kb": int(((x.left_bp >= 50_000) & (x.right_bp >= 50_000)).sum()),
                     "max_run_bp": int(x.run_bp.max()) if len(x) else 0, "max_units": int(x.units.max()) if len(x) else 0})
    pd.DataFrame(rows).to_csv(T / "opgen_rdna_signature_summary.tsv", sep="\t", index=False)
    fs = pd.read_csv(D / "work/signature/signature_fragment_sizes_ge4.tsv", sep="\t")
    fs[["size_kb", "class"]].to_csv(T / "opgen_rdna_signature_fragment_sizes.tsv", sep="\t", index=False)
    obs4 = sum(v for k, v in ss["max_run_units_hist"].items() if int(k) >= 4)
    shu4 = sum(v for k, v in ss["shuffled_max_run_units_hist"].items() if int(k) >= 4)

    summary = {
        "unit_digest": {"accession": "KY962518.1", "length_bp": L, "spei_sites_1based": sites, "fragments_bp_circular": frs},
        "molecules_total": ss["molecules_scanned"],
        "signature": ss,
        "sig_ge4": obs4, "sig_ge4_rate": obs4 / ss["molecules_scanned"], "sig_ge4_shuffled_rate": shu4 / ss["shuffled_control_n"],
        "b2_candidates_aligned": len(ba), "b2_alignment_records": len(b2),
        "decoys_total": n_decoy_total, "decoys_with_alignment": len(dba),
        "threshold": {"max_score_per_inner_chunk": S, "max_m_score": M, "candidates_accepted": int(thr[2]), "decoy_accept_rate": float(thr[3])},
        "rules": {"anchor_bp": args.anchor_bp, "anchor_sites": args.anchor_sites, "min_array_sites": args.min_array_sites, "delta": args.delta},
        "accepted_best_on_acro_array": int(JA.molecule.nunique()),
        "junction_molecules": int(jm.molecule.nunique()),
    }
    (T / "opgen_rdna_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    print(json.dumps(summary, indent=2, default=str))
    print(S_.to_string())


if __name__ == "__main__":
    main()
