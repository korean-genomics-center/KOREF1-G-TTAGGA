#!/usr/bin/env python3
"""09 — Table 5 workbook of the comparison with KOREF-S1 v2.1."""
import pandas as pd
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter
T = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification/results/tables"
CL = {"CenSat": "Centromeric satellite", "rDNA": "rDNA", "AcroPArm": "Acrocentric short arm, non-satellite", "SD": "Segmental duplication",
      "TeloSubtelo": "Telomere / subtelomere", "Other": "Other sequence"}
hp = {"hap1": "Paternal", "hap2": "Maternal"}
R = pd.read_csv(f"{T}/SuppTable_unaligned_regions_997.tsv", sep="\t"); N = pd.read_csv(f"{T}/SuppTable_prev_Ngaps_filled.tsv", sep="\t")
H = pd.read_csv(f"{T}/hdr_in_filled_by_class.tsv", sep="\t").set_index(["haplotype", "chrom"])
C = pd.read_csv(f"{T}/notal_chr_by_class_bp.tsv", sep="\t"); C["Haplotype"] = C.hap.map(hp)
a = pd.DataFrame({"Haplotype": C.Haplotype, "Chromosome": C.chrom, "Chromosome length (bp)": C.chrom_len_bp, "Alignment gaps": C.n_merged_regions,
                  **{f"{v} (bp)": C[k] for k, v in CL.items()}, "Total alignment gap (bp)": C.total_bp, "% of chromosome": C.pct_of_chrom.round(2),
                  "N-gap only: sequence at placed N-gaps reported as HDR (bp)": [int(H.total_bp[(h, c)]) for h, c in zip(C.Haplotype, C.chrom)]})
G = pd.read_csv(f"{T}/genome_partition_vs_previous.tsv", sep="\t").set_index(["haplotype", "chrom"])
for k, n in (("HDR", "Highly diverged, all (bp)"), ("inversion", "Inverted (bp)"), ("translocation", "Translocated (bp)"), ("duplication", "Duplicated (bp)"), ("collinear", "Collinear (bp)")):
    a[n] = [int(G.loc[(h, c), k]) for h, c in zip(C.Haplotype, C.chrom)]
assert (a["Total alignment gap (bp)"] + a[["Highly diverged, all (bp)", "Inverted (bp)", "Translocated (bp)", "Duplicated (bp)", "Collinear (bp)"]].sum(axis=1) == a["Chromosome length (bp)"]).all()
tot = a.select_dtypes("number").sum(); tot["% of chromosome"] = round(100 * tot["Total alignment gap (bp)"] / tot["Chromosome length (bp)"], 2)
a = pd.concat([a, pd.DataFrame([{"Haplotype": "Both", "Chromosome": "all", **tot}])], ignore_index=True)
ctx = {"N-gap, exact": "Also at an N-gap", "N-gap, approximate": "In an interval with N-gaps (approximate)", "beyond previous scaffold end": "Beyond the end of the previous chromosome", "no N-gap": "Within the chromosome, no N-gap nearby"}
b = pd.DataFrame({"Haplotype": R.haplotype, "Chromosome": R.chrom, "Start (0-based)": R.start, "End": R.end, "Length (bp)": R.length_bp, "Main class": R.main_class.map(CL),
                  **{f"{v} (bp)": R[f"{k}_bp"] for k, v in CL.items()}, "Context": R.context.map(ctx), "Previous N-gaps": R.n_prev_Ngaps,
                  "Protein-coding genes (n)": R.n_protein_coding, "Protein-coding genes (≥50% of gene body)": R.protein_coding.fillna("")})
pm = {"within": "placed, one alignment", "between": "placed, between two blocks", "overlap": "placed, flanks overlap", "bracketed": "approximate"}
c = pd.DataFrame({"Haplotype": N.haplotype, "Chromosome": N.chrom, "Filled interval start (0-based)": N.start, "Filled interval end": N.end, "Placement": N.placement.map(pm),
                  "N-gap size in KOREF-S1 v2.1 (bp)": N.N_bp_prev, "KOREF1-G-TTAGGA interval (bp)": N.filled_bp, "Main class": N.main_class.map(CL)})
Q = pd.read_csv(f"{T}/hdr_structural_records.tsv", sep="\t")
q = pd.DataFrame({"Haplotype": Q.haplotype, "Chromosome": Q.chrom, "Start (0-based)": Q.start, "End": Q.end, "Length (bp)": Q.length_bp,
                  "Difference": Q.type.replace("HDR", "highly diverged"), "SyRI type": Q.syri_type})
out = f"{T}/SuppTable_Sx_previous_release_comparison.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    for n, d, t in (("a_by_chromosome", a, "a. Alignment gaps of KOREF-S1 v2.1 by chromosome and sequence class, in KOREF1-G-TTAGGA coordinates"),
                    ("b_alignment_gaps", b, "b. The 997 alignment gaps (KOREF1-G-TTAGGA sequence without alignment to KOREF-S1 v2.1)"),
                    ("c_N_gaps", c, "c. N-gaps (≥100 bp) of KOREF-S1 v2.1 placed on KOREF1-G-TTAGGA"),
                    ("d_other_differences", q, "d. Other differences from KOREF-S1 v2.1 reported by SyRI (records can overlap; sheet a counts each base once)")):
        d.to_excel(w, sheet_name=n, index=False, startrow=1)
        s = w.sheets[n]; s["A1"] = t; s["A1"].font = Font(bold=True); s.freeze_panes = "C3"
        for i, col in enumerate(d.columns, 1):
            s.column_dimensions[get_column_letter(i)].width = min(34, max(12, len(str(col)) * 0.7))
            s.cell(2, i).alignment = Alignment(wrap_text=True, vertical="top")
print(len(a), len(b), len(c)); print(a.tail(1).T.to_string())
