#!/usr/bin/env python3
"""32 / KI_P_LC3: combine OpGen (02), Bionano (04) and site-desert (05) outputs into one per-arm comparison table,
an evidence table for chr15_Hap1:0-2,395,397 and a summary JSON with the verdict (cf. 27 addendum_chr13_chr22_evidence).
Outputs: results/tables/lc3_per_arm_comparison.tsv, lc3_evidence.tsv, lc3_summary.json
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/32_OpticalMap_LC3_chr15")
T = D / "results/tables"
C = "chr15_Hap1"
SEG = {"pter": (50_000, 475_000), "satellite": (500_000, 1_725_000), "DJside": (1_750_000, 2_370_397)}


def main():
    og = pd.read_csv(T / "opgen_lc3_distal_arm_summary.tsv", sep="\t").set_index("contig")
    bn = pd.read_csv(T / "bionano_lc3_distal_arm_summary.tsv", sep="\t").set_index("contig")
    sd = pd.read_csv(T / "site_deserts_distal_arms.tsv", sep="\t").set_index("contig")
    ocp = pd.read_csv(T / "opgen_lc3_crossing_profile.tsv", sep="\t")
    bcp = pd.read_csv(T / "bionano_lc3_crossing_profile.tsv", sep="\t")
    om = pd.read_csv(T / "opgen_lc3_molecules.tsv", sep="\t")
    bm = pd.read_csv(T / "bionano_lc3_molecules.tsv", sep="\t")
    par = pd.read_csv(T / "opgen_lc3_insilico_paralogy_all_arms.tsv", sep="\t")
    osum = json.load(open(T / "opgen_lc3_summary.json"))
    bsum = json.load(open(T / "bionano_lc3_summary.json"))

    def at(df, c, off, col):
        x = df[(df.contig == c) & (df.offset_from_DJ_bp == off)]
        return int(x[col].iloc[0]) if len(x) else None

    rows = []
    for c in og.index:
        rows.append({"contig": c, "parent": og.loc[c, "parent"], "distal_len_bp": int(og.loc[c, "distal_len_bp"]),
                     "SpeI_free_block": f"{sd.loc[c, 'largest_SpeI_gap']} ({sd.loc[c, 'largest_SpeI_gap_bp']/1e3:.0f} kb)",
                     "BspQI_free_block": f"{sd.loc[c, 'largest_BspQI_gap']} ({sd.loc[c, 'largest_BspQI_gap_bp']/1e3:.0f} kb)",
                     "opgen_DJ_cross_accepted": int(og.loc[c, "DJ_crossing_accepted"]), "opgen_DJ_cross_unique": int(og.loc[c, "DJ_crossing_unique_exact"]),
                     "opgen_DJ_cross_unique_50kb5": int(og.loc[c, "DJ_crossing_unique_exact_50kb5"]),
                     "opgen_DJ_cross_spc_only": int(og.loc[c, "DJ_crossing_spc_only"]),
                     "opgen_DJ_junction_unique_max_distal_reach_kb": round(float(og.loc[c, "DJ_junction_max_distal_reach_unique_exact_bp"] or 0) / 1e3, 1),
                     "opgen_unique_cross_DJ-100kb": at(ocp, c, -100_000, "crossing_accepted_unique_exact"),
                     "opgen_unique_cross_DJ-200kb": at(ocp, c, -200_000, "crossing_accepted_unique_exact"),
                     "opgen_unique_depth_informative_bins": float(og.loc[c, "mean_depth_unique_exact_informative"]),
                     "opgen_accepted_depth_informative_bins": float(og.loc[c, "mean_depth_accepted_informative"]),
                     "opgen_frac_points_unique_ge1": float(og.loc[c, "frac_points_unique_exact_ge1"]),
                     "opgen_unique_contiguous_from_DJ_kb": int(og.loc[c, "unique_exact_contiguous_from_DJ_kb"]),
                     "opgen_insilico_frac_windows_nonself_within_3": float(og.loc[c, "frac_windows_nonself_within_3"]),
                     "bionano_DJ_cross_best": int(bn.loc[c, "DJ_crossing_best_n"]), "bionano_DJ_cross_chrU": int(bn.loc[c, "DJ_crossing_chrU"]),
                     "bionano_DJ_cross_hapU": int(bn.loc[c, "DJ_crossing_hapU"]),
                     "bionano_chrU_cross_DJ-100kb": at(bcp, c, -100_000, "crossing_chrU"),
                     "bionano_frac_points_chrU_ge1": float(bn.loc[c, "frac_points_chrU_ge1"]),
                     "bionano_chrU_contiguous_from_DJ_kb": int(bn.loc[c, "chrU_contiguous_from_DJ_kb"])})
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(T / "lc3_per_arm_comparison.tsv", sep="\t", index=False)
    oth = cmp_[cmp_.contig != C]

    def seg(df, lo, hi, col):
        x = df[(df.contig == C) & (df.pos >= lo) & (df.pos <= hi) & (df.offset_from_DJ_bp < 0)][col]
        return f"{int(x.min())}-{int(x.max())}"

    lc3 = cmp_[cmp_.contig == C].iloc[0]
    acc = om[om.tier == "accepted"]
    ev = [
        ("single molecule spanning 0-2.395 Mb", "OpGen + Bionano", "0 / 0",
         f"interval 2.395 Mb > longest OpGen molecule {osum['longest_opgen_molecule_bp']/1e6:.2f} Mb and longest Bionano molecule in the set "
         f"{bsum['longest_molecule_any_bp']/1e6:.2f} Mb; longest single-molecule extent inside the interval: OpGen {osum['lc3']['max_single_molecule_site_extent_in_LC3_bp']/1e3:.0f} kb "
         f"(uniquely placed accepted {osum['lc3']['max_extent_accepted_unique_exact_bp']/1e3:.0f} kb), Bionano {bsum['lc3_max_single_molecule_extent_bp']/1e3:.0f} kb"),
        ("optically uninformative satellite block", "in-silico", f"SpeI {sd.loc[C, 'largest_SpeI_gap']} Mb; BspQI {sd.loc[C, 'largest_BspQI_gap']} Mb",
         f"no SpeI site over {sd.loc[C, 'largest_SpeI_gap_bp']/1e3:.0f} kb and no Nt.BspQI label over {sd.loc[C, 'largest_BspQI_gap_bp']/1e3:.0f} kb "
         f"(CenSat {sd.loc[C, 'SpeI_gap_censat']}); every acrocentric distal arm has such a block (SpeI {sd.largest_SpeI_gap_bp.min()/1e3:.0f}-{sd.largest_SpeI_gap_bp.max()/1e3:.0f} kb)"),
        ("molecules crossing points in the satellite block 0.50-1.725 Mb", "OpGen accepted / spc-only; Bionano best",
         f"{seg(ocp, *SEG['satellite'], 'crossing_accepted')} / {seg(ocp, *SEG['satellite'], 'crossing_spc_only')}; "
         f"{seg(bcp, 500_000, 1_550_000, 'crossing_best_n')}",
         "no molecule links the p-ter segment to the DJ-side segment; the same holds on all 10 distal arms (points with 0 uniquely placed OpGen crossings per arm: "
         f"{int(og.points_0_unique_exact.min())}-{int(og.points_0_unique_exact.max())} of 42-74)"),
        ("p-ter segment 0.05-0.475 Mb crossings", "OpGen accepted (unique); Bionano chrU",
         f"{seg(ocp, *SEG['pter'], 'crossing_accepted')} ({seg(ocp, *SEG['pter'], 'crossing_accepted_unique_exact')}); {seg(bcp, 100_000, 350_000, 'crossing_chrU')}",
         "map-distinct from other arms (in-silico windows 0.10-0.58 Mb: nearest non-self >= +11.6, chr13_Hap1); accepted depth 0.9-1.3x the single-copy reference in windows 0-0.48 Mb"),
        ("DJ-side segment 1.75-2.37 Mb crossings", "OpGen accepted (unique); Bionano best (chrU)",
         f"{seg(ocp, *SEG['DJside'], 'crossing_accepted')} ({seg(ocp, *SEG['DJside'], 'crossing_accepted_unique_exact')}); "
         f"{seg(bcp, *SEG['DJside'], 'crossing_best_n')} ({seg(bcp, *SEG['DJside'], 'crossing_chrU')})",
         "uniquely placed OpGen crossings fall to 2-4 over the last 175 kb before the DJ (1 at the DJ) while accepted crossings stay at 5-11: in-silico windows 1.96-2.38 Mb lie within +3.0 to +3.3 of pat chr22 block B "
         "(SpeI-identical to chr13_Hap1 1.65-2.60 Mb); 0.48-0.88 Mb is SpeI-identical to chr13_Hap1 0.45-0.84 Mb"),
        ("DJ boundary 2,395,397 crossed (>=3 sites/20 kb each side)", "OpGen",
         f"{lc3.opgen_DJ_cross_accepted} accepted, {lc3.opgen_DJ_cross_unique} uniquely placed; spc-only {lc3.opgen_DJ_cross_spc_only}; decoys 0",
         f"other 9 arms: uniquely placed {oth.opgen_DJ_cross_unique.min()}-{oth.opgen_DJ_cross_unique.max()} (pat chr13 1, mat chr13 3, rest 4-14); "
         "unique molecule omdb_981144183: 7 sites/120 kb in the distal arm, 7 sites/194 kb into the array, margin +8.1 (mat chr22 DJ), +11.1 vs chr13_Hap1"),
        ("DJ boundary 2,395,397 crossed", "Bionano",
         f"{lc3.bionano_DJ_cross_best} best-placed, {lc3.bionano_DJ_cross_chrU} chromosome-unique, {lc3.bionano_DJ_cross_hapU} haplotype-unique",
         f"other 9 arms: haplotype-unique {oth.bionano_DJ_cross_hapU.min()}-{oth.bionano_DJ_cross_hapU.max()} (pat chr13 1, mat chr13 0, pat chr22 0); "
         f"deepest haplotype-unique DJ-crossing molecule reaches {bm[(bm.crosses_DJ_20kb3) & (bm.hapU)].LC3_extent_bp.max()/1e3:.0f} kb into the distal arm"),
        ("consensus map across DJ", "Bionano consensus", "map 788 (conf 209.7) chr15_Hap1 1.574-3.936 Mb",
         "covers the DJ-side 821 kb of the interval from the satellite-block edge through the array into the proximal flank; best on chr15_Hap1 by +34.3 over chr15_Hap2; "
         "its distal part also aligns to chr13_Hap1/chr13_Hap2/chr14_Hap2 as secondary placements"),
        ("distal-arm uniquely placed depth (informative 100-kb bins)", "OpGen accepted",
         f"{lc3.opgen_unique_depth_informative_bins:.2f}",
         f"other arms {oth.opgen_unique_depth_informative_bins.min():.2f}-{oth.opgen_unique_depth_informative_bins.max():.2f} (pat chr13 0.59); "
         "informative bins lie only in the p-ter and DJ-side segments"),
        ("map-level paralogy (fraction of 350-kb windows with a non-self copy within 3)", "OpGen in-silico",
         f"{lc3.opgen_insilico_frac_windows_nonself_within_3:.2f}",
         f"other arms {oth.opgen_insilico_frac_windows_nonself_within_3.min():.2f}-{oth.opgen_insilico_frac_windows_nonself_within_3.max():.2f} (pat chr13 0.84, mat chr13 0.47)"),
    ]
    evd = pd.DataFrame(ev, columns=["claim", "platform", "value", "context"])
    evd.to_csv(T / "lc3_evidence.tsv", sep="\t", index=False)

    verdict = ("cannot be adjudicated: no single OpGen or Bionano molecule spans chr15_Hap1:0-2.395 Mb or crosses its central "
               "0.84-0.99 Mb HSat1A/HSat3 block, which carries no SpeI site or Nt.BspQI label; the distal boundary of the first pat chr15 rDNA "
               "array is crossed by single molecules (OpGen 4 accepted, 1 uniquely placed; Bionano 15 best-placed, 10 haplotype-unique), "
               "and the p-ter and DJ-side segments are each covered by uniquely placed molecules, but the segments flanking the satellite block "
               "are SpeI-map paralogous to pat chr13 / pat chr22 block B, so optical maps cannot confirm the arm's internal order or its "
               "paternal chr15 assignment")
    out = {"interval": osum["interval"], "verdict": verdict,
           "opgen": {"lc3": osum["lc3"], "per_arm_DJ_unique": dict(zip(cmp_.contig, cmp_.opgen_DJ_cross_unique))},
           "bionano": {k: bsum[k] for k in ("lc3_molecules_best_placed", "lc3_molecules_chrU", "lc3_molecules_hapU", "lc3_max_single_molecule_extent_bp", "lc3_DJ_crossing")},
           "bionano_per_arm_DJ_hapU": dict(zip(cmp_.contig, cmp_.bionano_DJ_cross_hapU)),
           "site_deserts": sd[["largest_SpeI_gap", "largest_SpeI_gap_bp", "largest_BspQI_gap", "largest_BspQI_gap_bp"]].to_dict(orient="index")}
    (T / "lc3_summary.json").write_text(json.dumps(out, indent=2, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
    print(evd.to_string())
    print(cmp_.to_string())


if __name__ == "__main__":
    main()
