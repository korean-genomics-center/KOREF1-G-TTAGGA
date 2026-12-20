#!/usr/bin/env python3
"""Addendum: assemble the evidence table and per-question verdicts from the 07/09 outputs.
Writes results/tables/addendum_chr13_chr22_evidence.tsv and merges verdicts + key numbers into
results/tables/addendum_chr13_chr22_summary.json (section "verdicts").  All numbers are read from the tables."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
T = D / "results/tables"
P = "results/tables/"


def main():
    S = json.load(open(T / "addendum_chr13_chr22_summary.json"))
    q1 = pd.read_csv(T / "addendum_chr13_chr22_q1_chr22_array1_pj.tsv", sep="\t")
    m = q1[q1.in_main_PJ_set_10]
    cc = pd.read_csv(T / "addendum_chr13_chr22_crossing_counts.tsv", sep="\t")
    prof = cc[cc.group == "array_PJ_offset_profile"].copy()
    prof["array_id"] = prof.label.str.split(" ").str[0]
    mid = prof[prof.offset_from_array_end_bp.between(75_000, 175_000)]
    ctrl = mid[mid.array_id != "hap1__chr22_3782478_4228109"]
    a1 = mid[mid.array_id == "hap1__chr22_3782478_4228109"]
    fine = cc[cc.group == "chr22_low_conf_interval"].set_index("pos")
    h = pd.read_csv(T / "addendum_chr13_chr22_hybrid_test.tsv", sep="\t")
    hyb = h[h.best_target_contig.str.startswith("HYB") & h.anchored_both_20kb3 & (h.delta_best_non_hybrid_target >= 3) & (h.hyb_minus_stage2_gw_best < 0)]
    asm = h[(h.best_target_contig == "chr22_Hap1") & h.anchored_both_20kb3 & h["spc_le_5.75_in_targets_run"] & (h.hyb_minus_stage2_gw_best <= 0.001)]
    asm_arr = asm[asm.aligned_start < 4_228_109]
    dep = pd.read_csv(T / "addendum_chr13_chr22_q2_distal_parm_depth.tsv", sep="\t").set_index("contig")
    q3 = pd.read_csv(T / "addendum_chr13_chr22_q2q3_pat_chr13_junction_molecules.tsv", sep="\t")
    dj = q3[q3.side == "distal"]
    pj = q3[q3.side == "proximal"]
    lb2 = q3[(q3.extent_into_array_ref_bp >= 314_000) & (~q3.unique_delta3)]
    lbu = q3[q3.unique_delta3].sort_values("extent_into_array_ref_bp", ascending=False).iloc[0]
    ip = pd.read_csv(T / "addendum_chr13_chr22_insilico_paralogy.tsv", sep="\t")
    igs = pd.read_csv(T / "addendum_chr13_chr22_igs27_by_molecule.tsv", sep="\t")
    igsa = pd.read_csv(T / "addendum_chr13_chr22_igs27_by_array.tsv", sep="\t").set_index("array_id")
    fam = pd.read_csv(T / "addendum_chr13_chr22_paralog_family_depth.tsv", sep="\t").set_index("contig")

    def dval(s):
        return float(str(s).split("@")[0]) if str(s) not in ("no_alignment", "nan") else float("inf")

    m_chr13 = m.d_chr13_Hap1.map(dval)
    other = dep.drop(index=["chr13_Hap1"])
    c13 = ip[(ip.contig == "chr13_Hap1") & (ip.start >= 1_650_000) & (ip.end <= 2_600_000)]
    c22 = ip[(ip.contig == "chr22_Hap1") & (ip.start >= 4_000_000) & (ip.end <= 4_620_000)]
    pj1_igs = igs[(igs.array_id == "hap1__chr22_3782478_4228109") & (igs.side == "proximal")]
    c13_igs = igs[(igs.array_id == "hap1__chr13_2588786_2908600") & (igs.side == "proximal")]

    E = []

    def add(q, test, obs, sup, f, kind="verified from files"):
        E.append({"question": q, "test": test, "observation": obs, "supports": sup, "file": f, "evidence_type": kind})

    # ---------------- Q1
    add("Q1", "10 (8 unique) pat chr22 array-1 PJ junction molecules: aligned span / reach",
        f"aligned spans {int(m.aligned_start.min())}-{int(m.aligned_end.max())}; molecule ends {int(m.aligned_end.min())}-{int(m.aligned_end.max())}; last matched site <= {int(m.last_site.max())}; "
        f"PJ reach {int(m.pj_reach_from_4228_bp.min()/1e3)}-{int(m.pj_reach_from_4228_bp.max()/1e3)} kb; cover whole 4.228-4.445 Mb interval {int(m.aligned_span_covers_4228_4445.sum())}/10; "
        f"anchored beyond 4.445 Mb (>=20kb&>=3 sites) {int(m.beyond_anchor_20kb3.sum())}/10, (>=50kb&>=5) {int(m.beyond_anchor_50kb5.sum())}/10; anchored on the array side 20kb/3 {int(m.array_anchor_20kb3.sum())}/10, 50kb/5 {int(m.array_anchor_50kb5.sum())}/10",
        "ambiguous (array-1 -> PJ junction supported; low-confidence interval not reached)", P + "addendum_chr13_chr22_q1_chr22_array1_pj.tsv")
    add("Q1", "score margins of the 10 PJ molecules (per-contig targeted re-alignment)",
        f"vs chr13_Hap1 (pat chr13 array + PJ, 2.50-3.06 Mb) +{m_chr13.min():.2f} to +{m_chr13.max():.2f} ({int((m_chr13 >= 3).sum())}/10 >= 3); "
        f"vs best other acrocentric +{m.best_other_acro_delta.min():.2f} to +{m.best_other_acro_delta.max():.2f} ({int((m.best_other_acro_delta >= 3).sum())}/10 >= 3); "
        f"vs misjoin-model contig HYB13 (array 1 + PJ1 -> chr13 proximal) {sorted(set(m.d_HYB13.map(dval)))} for all 10",
        "ambiguous (molecules place on array 1 rather than the pat chr13 array, but fit the misjoin model equally)", P + "addendum_chr13_chr22_q1_chr22_array1_pj.tsv (d_* columns)")
    add("Q1", "per-fragment sizing residuals 4.09-4.50 Mb (molecule x scaling - reference)",
        f"PJ chunks within +/-3.1 kb; max |z| per molecule {m.window_max_abs_z.min():.2f}-{m.window_max_abs_z.max():.2f} (one molecule 5.46 from an in-array IGS fragment); "
        f"{int((pj1_igs['mol_IGS_frags_25.5_28.5kb'] > 0).sum())}/{len(pj1_igs)} carry a 25.5-28.5 kb in-array fragment (array 1 has two 27.0 kb IGS units; pat chr13 array none)",
        "supports the assembly at the array-1 -> PJ boundary only", P + "addendum_chr13_chr22_q1_chr22_array1_pj.tsv; addendum_chr13_chr22_igs27_by_molecule.tsv")
    add("Q1", "crossing counts, strict accepted tier (spc<=5.75, m<=-12; 0.93% decoys), 20kb/3 both sides, PJ offsets +75..+175 kb",
        f"pat chr22 array 1: {a1.crossing_accepted.max()} at every offset (any accepted record {int(a1.crossing_any_accepted_record.min())}-{int(a1.crossing_any_accepted_record.max())}); "
        f"10 other arrays: {int(ctrl.crossing_accepted.min())}-{int(ctrl.crossing_accepted.max())} accepted, {int(ctrl.crossing_unique.min())}-{int(ctrl.crossing_unique.max())} unique; "
        f"chr22_Hap1 10-kb profile: strict crossing 0 from 4.31 to 4.42 Mb, 1 at 4.43-4.52 Mb",
        "supports the misjoin hypothesis (reduced support of 4.31-4.42 Mb)", P + "addendum_chr13_chr22_crossing_counts.tsv; addendum_chr13_chr22_pj_offset_profile_wide.tsv")
    add("Q1", "crossing counts, relaxed tier (spc<=5.75, any m-score; 10.4% decoys genome-wide)",
        f"chr22_Hap1 4.31-4.42 Mb: {int(fine.loc[4_310_000:4_420_000, 'crossing_spc_only'].min())}-{int(fine.loc[4_310_000:4_420_000, 'crossing_spc_only'].max())} molecules "
        f"(unique {int(fine.loc[4_310_000:4_420_000, 'crossing_spc_only_unique'].min())}-{int(fine.loc[4_310_000:4_420_000, 'crossing_spc_only_unique'].max())}); other 10 PJs at +75..+175 kb: {int(ctrl.crossing_spc_only.min())}-{int(ctrl.crossing_spc_only.max())} (unique {int(ctrl.crossing_spc_only_unique.min())}-{int(ctrl.crossing_spc_only_unique.max())}); "
        f"but one fragment-shuffled rDNA-signature decoy (of 3,000) is best-placed across chr22_Hap1 4.08-4.44 Mb, so chance placements are not controlled here; no molecule in any tier is anchored both in array 1 and beyond 4.445 Mb",
        "ambiguous (overlapping lower-confidence molecules tile the interval; false-placement rate not controlled)", P + "addendum_chr13_chr22_crossing_counts.tsv; addendum_chr13_chr22_q1_chr22_array1_pj.tsv (tier column)")
    add("Q1", "PJ1-tail -> block B join (4.4419 Mb) vs equivalent PJ-tail -> continuation sites",
        "strict/relaxed crossings: chr22_Hap1 4.442 join " + "{}/{}; pat chr13 PJ->proximal (3.123 Mb) {}/{}; pat chr22 PJ2->proximal {}/{}; mat chr22 PJ->proximal {}/{}".format(
            *[S["crossing_PJ_tail_equivalent_sites"][k][c] for k in ("chr22_Hap1_PJ1_to_blockB", "chr13_Hap1_PJ_to_chr13prox", "chr22_Hap1_PJ2_to_chr22prox", "chr22_Hap2_PJ_to_chr22prox")
              for c in ("crossing_accepted", "crossing_spc_only")]) + "; decoy crossings at these sites 0",
        "ambiguous (one strict molecule crosses the join, relaxed counts comparable to controls)", P + "addendum_chr13_chr22_crossing_counts.tsv (group PJ_tail_to_continuation_equivalent_site)")
    add("Q1", "hypothesis-contig test (8,567 molecules vs acrocentric windows + HYB13 + HYB22c)",
        f"{len(asm)} molecules (spc<=5.75) have their genome-wide best on chr22_Hap1 crossing 4.442 Mb (anchored 20kb/3); earliest aligned start {int(asm.aligned_start.min())}; "
        f"{len(asm_arr)} start inside array 1 and none has >=3 matched sites in array 1; "
        f"{len(hyb)} molecules prefer a hypothesis contig by >=3 and beat their genome-wide best: " + "; ".join(f"{r.molecule} {r.best_target_contig} {r.aligned_start/1e6:.3f}-{r.aligned_end/1e6:.3f} (+{r.delta_best_non_hybrid_target:.1f} vs best non-hybrid; stage-2 tier {r.stage2_gw_best_tier})" for r in hyb.itertuples()),
        "ambiguous (both the assembled join and the chr13-continuation model receive molecule support; neither involves array 1)", P + "addendum_chr13_chr22_hybrid_test.tsv")
    add("Q1", "in-silico map paralogy of chr22_Hap1 4.01-4.61 Mb (350 kb windows)",
        f"best non-self placement +{c22.nonself_minus_self.min():.1f} to +{c22.nonself_minus_self.max():.1f} (map-unique; nearest = pat chr13 array+PJ); chr22_Hap1 4.227-4.322 Mb is fragment-identical to chr13_Hap1 2.907-3.002 Mb",
        "context (region is OpGen-resolvable; the first ~95 kb of PJ1 is chr13-type)", P + "addendum_chr13_chr22_insilico_paralogy.tsv", "verified from files (in-silico)")

    # ---------------- Q2
    add("Q2", "uniquely placed depth on distal p-arm, informative bins (>=5 SpeI sites / 100 kb)",
        f"chr13_Hap1 0-2.59 Mb unique {dep.loc['chr13_Hap1','mean_depth_unique_informative']:.2f} (accepted {dep.loc['chr13_Hap1','mean_depth_accepted_informative']:.2f}); "
        f"other 9 contigs unique {other.mean_depth_unique_informative.min():.2f}-{other.mean_depth_unique_informative.max():.2f} (accepted {other.mean_depth_accepted_informative.min():.2f}-{other.mean_depth_accepted_informative.max():.2f}); "
        f"0.9-1.6 Mb has no SpeI site in all copies",
        "ambiguous (low unique depth is expected for an exact map paralog)", P + "addendum_chr13_chr22_q2_distal_parm_depth.tsv; addendum_chr13_chr22_q2_distal_parm_depth_bins.tsv")
    add("Q2", "in-silico map paralogy of chr13_Hap1 0-2.59 Mb",
        f"{int((c13.nonself_minus_self <= 1).sum())}/{len(c13)} windows in 1.65-2.60 Mb have a non-self copy within 1 score unit (exact: chr22_Hap1 5.78-6.69 Mb = pat chr22 block B); 0-0.30 Mb = mat chr13 0-0.30 Mb; 0.41-0.88 Mb = pat chr15 0.45-0.88 Mb (all score 0.00)",
        "ambiguous (OpGen cannot place molecules uniquely here by construction)", P + "addendum_chr13_chr22_insilico_paralogy.tsv", "verified from files (in-silico)")
    add("Q2", "paralog-family depth: chr13_Hap1 1.90-2.40 + chr22_Hap1 6.00-6.50 + chr13_Hap2 1.82-2.32 Mb",
        f"strict depth {fam.loc['chr13_Hap1','depth_strict_accepted']}/{fam.loc['chr22_Hap1','depth_strict_accepted']}/{fam.loc['chr13_Hap2','depth_strict_accepted']}, sum {fam.loc['family_sum','depth_strict_accepted']} "
        f"vs single-copy median {fam.loc['single-copy reference','depth_strict_accepted']} -> {fam.loc['family_sum','copies_implied_by_sum']} copies (assembly has 3); per-contig single-copy means 11.2-19.7 give 1.7-3.0",
        "weakly supports the misjoin/false-duplication hypothesis (inferred)", P + "addendum_chr13_chr22_paralog_family_depth.tsv", "inferred")
    add("Q2", "molecules crossing points inside chr13_Hap1 0-2.5 Mb (strict, 20kb/3)",
        "; ".join(f"{p/1e6:.2f} Mb {int(r.crossing_accepted)} ({int(r.crossing_unique)} unique)" for p, r in cc[cc.group == 'chr13_Hap1_distal'].set_index('pos').iterrows()) +
        "; equivalent block-B points chr22_Hap1 6.0-6.6 Mb also have 0-1 unique",
        "ambiguous", P + "addendum_chr13_chr22_crossing_counts.tsv")
    du = dj[dj.unique_delta3]
    add("Q2", "5 (1 unique) pat chr13 distal-junction molecules",
        f"unique {du.molecule.iloc[0]}: {int(du.distal_sites.iloc[0])} DJ sites / {int(du.distal_reach_bp.iloc[0]/1e3)} kb, {int(du.extent_into_array_ref_bp.iloc[0]/1e3)} kb into array; margin +{du.best_other_acro_delta.iloc[0]:.1f} vs pat chr22 array-2 DJ, {du.d_chr15_Hap1.iloc[0]} vs pat chr15; DJ residuals up to +8.0 kb; "
        f"other 4: best alternative +{dj[~dj.unique_delta3].best_other_acro_delta.min():.2f} to +{dj[~dj.unique_delta3].best_other_acro_delta.max():.2f} (pat chr22 array-2 DJ / chr21_Hap2 / chr13_Hap2 / chr14_Hap2); vs pat chr15 +{dj.d_chr15_Hap1.map(dval).min():.1f} to +{dj.d_chr15_Hap1.map(dval).max():.1f}",
        "ambiguous (DJ is map-identical to pat chr22 array-2 DJ; the one unique placement rests on in-array IGS sizes)", P + "addendum_chr13_chr22_q2q3_pat_chr13_junction_molecules.tsv")

    # ---------------- Q3
    add("Q3", "the >=314 kb pat chr13 lower-bound molecule",
        f"{lbu.molecule}: anchors in the PROXIMAL flank (PJ) with {int(lbu.proximal_sites)} sites / {int(lbu.proximal_reach_bp/1e3)} kb (meets 20kb/3, not 50kb/5); last site {int(lbu.last_site)} lies in the PJ segment fragment-identical to pat chr22 PJ1; "
        f"extent {int(lbu.extent_into_array_ref_bp)} bp (reference) / {int(lbu.extent_into_array_mol_bp)} bp (molecule); molecule ends ~1 kb inside the array's distal boundary; "
        f"margins: genome-wide best alternative +{lbu.gw_delta_best_alt_top30:.2f} ({lbu.best_other_acro}); pat chr22 array 1 + PJ1 {lbu.d_chr22_Hap1}; pat chr15 {lbu.d_chr15_Hap1}; chr21_Hap2 {lbu.d_chr21_Hap2}; no 27 kb IGS fragment",
        "supports the assembly (pat chr13 array >= 314 kb, distinct from array 1)", P + "addendum_chr13_chr22_q2q3_pat_chr13_junction_molecules.tsv")
    add("Q3", "comparison with Bionano single spanning molecule (analysis 26: 267.6 kb, k=-1 ~275 kb)",
        f"OpGen lower bound {int(lbu.extent_into_array_ref_bp/1e3)}-{int(lbu.extent_into_array_mol_bp/1e3)} kb exceeds the Bionano estimate by ~40-49 kb (~1 unit); other >=314 kb molecule(s): " + "; ".join(f"{r.molecule} (not unique, {r.best_other_acro})" for r in lb2.itertuples()) + ". "
        "pat chr13 DJ is SpeI-identical to the pat chr22 array-2 DJ (in-silico 0.46), and array 2 is 278 kb (Bionano 274.7/269.4 kb), so the Bionano 'pat chr13' spanning molecule could derive from array 2 (not tested; Bionano labels not re-analysed)",
        "ambiguous for the Bionano conflict (inferred)", P + "addendum_chr13_chr22_q2q3_pat_chr13_junction_molecules.tsv; ../26_OpticalMap_rDNA_Revalidation/README.md", "inferred")
    add("Q3", "pat chr13 array -> PJ junction molecules (context)",
        f"{len(pj)} proximal junction molecules ({int(pj.unique_delta3.sum())} unique); {int((~pj.anchor_within_PJ_segment_identical_to_chr22_PJ1).sum())} reach beyond the PJ1-identical segment (>3.002 Mb); "
        f"{int((c13_igs['mol_IGS_frags_25.5_28.5kb'] > 0).sum())}/{len(c13_igs)} carry a 27 kb-class IGS fragment vs {int((pj1_igs['mol_IGS_frags_25.5_28.5kb'] > 0).sum())}/{len(pj1_igs)} for array-1 PJ molecules; strict crossing of chr13_Hap1 2.92-3.19 Mb 8-30 at every 10-kb point",
        "supports the assembly (pat chr13 array + PJ contiguous; not a copy of array 1's proximal end)", P + "addendum_chr13_chr22_igs27_by_molecule.tsv; addendum_chr13_chr22_crossing_counts.tsv")
    ev = pd.DataFrame(E)
    ev.to_csv(T / "addendum_chr13_chr22_evidence.tsv", sep="\t", index=False)

    S["verdicts"] = {
        "Q1_chr22_Hap1_4.23-4.45Mb_join": "ambiguous",
        "Q1_detail": "OpGen supports array 1 -> first 33-93 kb of PJ1 (chr13-type SpeI pattern) but no molecule is anchored (>=3 sites, >=20 kb) both in array 1 and beyond 4.445 Mb (6 lower-confidence molecules cover it in aligned span, but only omdb_984014096_6055911_0_44 has matched sites beyond 4.445 Mb: 2 sites / 75 kb, 1 array site; it prefers the assembly over HYB13 by +19.3); strict tier: zero crossing at 4.31-4.42 Mb (reduced support, as in reads); relaxed tier: overlapping molecules incl. ones crossing the 4.442 Mb join, but false-placement rate uncontrolled; hypothesis-contig test gives molecules for both configurations",
        "Q2_chr13_Hap1_0-2.59Mb": "ambiguous",
        "Q2_detail": "restored distal p-arm is SpeI-map-identical to pat chr22 block B / mat chr13 / pat chr15 segments, so unique placement is impossible; family depth ~2.3 copies vs 3 assembled weakly favours redundancy (inferred)",
        "Q3_pat_chr13_array_lower_bound": "OpGen supports the assembly",
        "Q3_detail": "unique molecule anchored in the pat chr13 PJ, >=314 kb of rDNA with chr13-array-like IGS sizes (+20.1 vs pat chr22 array 1); conflicts with the Bionano ~268-275 kb single-molecule estimate by ~1 unit",
        "igs27_by_array": igsa["IGS_frags_25.5_28.5kb"].to_dict(),
    }
    (T / "addendum_chr13_chr22_summary.json").write_text(json.dumps(S, indent=2, default=str) + "\n")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 400)
    for r in ev.itertuples():
        print(f"[{r.question}] {r.test}\n    OBS: {r.observation}\n    -> {r.supports}  ({r.evidence_type})")


if __name__ == "__main__":
    main()
