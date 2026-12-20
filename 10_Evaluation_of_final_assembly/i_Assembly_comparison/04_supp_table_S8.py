"""Supplementary Table 2: (a) quality of the assemblies in Figure 8C + other recent T2T genomes, (b) all QVs by k and k-mer database.
Figure 8C set (fixed order): KOREF1, CN1, T2T-YAO, I002C, HG002, CHM13. "NR" = not reported in the sources read."""
import csv
from pathlib import Path
B = Path(__file__).resolve().parent.parent; P1 = B.parents[1]
OLD = Path("/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/Compleasm_Evaluation")
NEW = B / "results/compleasm"
def comp(d):
    c = {}
    for l in open(d / "summary.txt"):
        if l[1:2] == ":" and "," in l: c[l[0]] = int(l.split(",")[1])
    assert sum(c.values()) == 11834, (d, c)
    return [c["S"] + c["D"], c["F"] + c["I"], c["M"]]
N = {r["assembly"]: (int(r["N_runs"]), int(r["N_bp"])) for r in csv.DictReader(open(B / "results/ngaps.tsv"), delimiter="\t")}
NR = "NR"; X = [NR] * 3
H = ["Assembly", "Version", "Haplotype", "Shown in Figure 8C", "N-gaps (no.)", "N-gap length (bp)", "QV, hybrid k = 31", "QV, hybrid k = 21", "GCI (HiFi + ONT)", "CRAQ AQI", "CRAQ R-AQI", "CRAQ S-AQI",
     "HMM-Flagger correctly haploid, HiFi (%)", "HMM-Flagger correctly haploid, ONT (%)", "Switch error, k = 21 (%)", "Complete genes (of 11,834)", "Fragmented genes", "Missing genes", "Sources"]
ROWS = [
 ["KOREF1-G-TTAGGA", "this study", "Paternal", "Yes", *N["KOREF1 pat"], 67.45, 71.05, 84.92, 99.77, 99.70, 99.85, 99.14, 99.73, "0.136", *comp(OLD/"Hap1"), "This study"],
 ["KOREF1-G-TTAGGA", "this study", "Maternal", "Yes", *N["KOREF1 mat"], 67.89, 70.14, 80.78, 99.69, 99.70, 99.69, 99.14, 99.73, "0.198", *comp(OLD/"Hap2"), "This study"],
 ["CN1", "v1.0.1 (a)", "Paternal", "Yes", *N["CN1 pat"], NR, 59.37, 77.90, NR, NR, NR, NR, NR, NR, *comp(OLD/"CN1/Paternal"), "QV, Yang et al. 2023; GCI, Chen et al. 2024"],
 ["CN1", "v1.0.1 (a)", "Maternal", "Yes", *N["CN1 mat"], NR, 60.11, 66.79, NR, NR, NR, NR, NR, NR, *comp(OLD/"CN1/Maternal"), "QV, Yang et al. 2023; GCI, Chen et al. 2024"],
 ["T2T-YAO", "v2.0", "Paternal", "Yes", *N["YAO pat"], 69.04, 78.23, NR, NR, NR, NR, NR, NR, 0.0038, *comp(NEW/"YAO_v2.0_pat"), "QV, Chu et al. 2025; switch error, Lou et al. 2026"],
 ["T2T-YAO", "v2.0", "Maternal", "Yes", *N["YAO mat"], 67.24, 74.84, NR, NR, NR, NR, NR, NR, 0.0017, *comp(NEW/"YAO_v2.0_mat"), "QV, Chu et al. 2025; switch error, Lou et al. 2026"],
 ["I002C", "v0.7 (c)", "Paternal", "Yes", *N["I002C pat"], NR, 83.08, NR, NR, NR, NR, NR, NR, NR, *comp(OLD/"I002C/Paternal"), "QV, I002C preprint 2025"],
 ["I002C", "v0.7 (c)", "Maternal", "Yes", *N["I002C mat"], NR, 82.05, NR, NR, NR, NR, NR, NR, NR, *comp(OLD/"I002C/Maternal"), "QV, I002C preprint 2025"],
 ["HG002 Q100", "v1.1", "Paternal", "Yes", *N["HG002 pat"], 69.30, 76.31, NR, NR, NR, NR, NR, NR, NR, *comp(NEW/"HG002_v1.1_pat"), "QV, Hansen et al. 2026"],
 ["HG002 Q100", "v1.1", "Maternal", "Yes", *N["HG002 mat"], 68.50, 76.11, NR, NR, NR, NR, NR, NR, NR, *comp(NEW/"HG002_v1.1_mat"), "QV, Hansen et al. 2026"],
 ["T2T-CHM13", "v2.0 (b)", "Haploid", "Yes", *N["CHM13"], NR, 73.94, 87.04, NR, NR, NR, NR, NR, NR, *comp(OLD/"CHM13_v2/Haploid"), "QV, Mc Cartney et al. 2022; GCI, Chen et al. 2024"],
 ["T2T-CQ", "v3.2", "Paternal", "No", 0, 0, 63.15, 66.59, 76.41, NR, 99.65, 99.79, 99.33, 99.17, "0.20", *X, "Wang et al. 2025"],
 ["T2T-CQ", "v3.2", "Maternal", "No", 0, 0, 63.72, 67.79, 77.76, NR, 99.61, 99.82, 99.33, 99.17, "0.19", *X, "Wang et al. 2025"],
 ["Chinese twin C33", "–", "Paternal", "No", 0, 0, 69.67, 75.56, 77.94, NR, NR, NR, NR, NR, 0.0393, *X, "Lou et al. 2026"],
 ["Chinese twin C33", "–", "Maternal", "No", 0, 0, 71.86, 81.08, 77.57, NR, NR, NR, NR, NR, 0.0365, *X, "Lou et al. 2026"],
 ["Chinese twin C35", "–", "Paternal", "No", 0, 0, 69.15, 75.33, 83.03, NR, NR, NR, NR, NR, 0.0871, *X, "Lou et al. 2026"],
 ["Chinese twin C35", "–", "Maternal", "No", 0, 0, 71.51, 80.41, 74.94, NR, NR, NR, NR, NR, 0.0764, *X, "Lou et al. 2026"],
]
NOTES = [
 "NR, not reported in the sources listed. Values of other assemblies are as published, except N-gaps of the Figure 8C assemblies (counted in the released sequences) and gene counts (compleasm v0.2.7, primates_odb12), which were computed in this study for every assembly.",
 "Read depth, k-mer recipe and tool version differ between studies, so small differences should not be interpreted. QVs computed at different k or from different k-mer databases are not directly comparable (see Supplementary Table 2b).",
 "(a) QV is from CN1 v0.8.1, for which the k-mer size is not stated in the original publication, and GCI is from CN1 v0.9. Lou et al. 2026 list 63.17 (paternal) and 64.98 (maternal) for CN1 v1.0.1 at k = 21.",
 "(b) QV is from T2T-CHM13 v1.1; v2.0 adds chromosome Y of HG002.",
 "(c) At k = 31, the I002C preprint gives 70.16 for its haploid assembly. Its per-haplotype k = 31 values are shown only in its Figure S9 and are not listed here.",
 "CRAQ AQI is the overall Assembly Quality Index of the haplotype; R-AQI and S-AQI are its regional and structural parts.",
 "HMM-Flagger values of KOREF1-G-TTAGGA and T2T-CQ are for the diploid assembly. All nine N-gaps of HG002 Q100 v1.1 lie at the rDNA arrays of the acrocentric chromosomes.",
 "Paternal haplotypes that carry chromosome Y lack the orthologs located on chromosome X.",
 "Sources: Yang et al. 2023, doi:10.1038/s41422-023-00849-5; Chen et al. 2024, doi:10.1093/bioinformatics/btae633; Chu et al. 2025, doi:10.1101/2025.08.01.667781; I002C preprint 2025, doi:10.1101/2025.07.12.664550; Hansen et al. 2026, doi:10.1016/j.cell.2026.06.016; "
 "Mc Cartney et al. 2022, doi:10.1038/s41592-022-01440-3; Wang et al. 2025, doi:10.1093/gpbjnl/qzaf118; Lou et al. 2026, doi:10.1038/s41421-026-00940-2.",
]
for r in ROWS: assert len(r) == len(H), r
def w(name, h, rows, notes):
    with open(B / "results" / name, "w", newline="") as f:
        o = csv.writer(f, delimiter="\t", lineterminator="\n"); o.writerow(h); o.writerows(rows)
    (B / "results" / name.replace(".tsv", "_notes.txt")).write_text("\n".join(notes) + "\n")
w("Supplementary_Table_8a.tsv", H, ROWS, NOTES)
# ---- 8b
src = list(csv.DictReader(open(P1 / "analyses/33_Fig2C_QV_Comparator/results/tables/SuppTable_QV_KOREF1_vs_T2T.tsv"), delimiter="\t"))
Hb = ["Assembly", "K-mer database", "k", "Paternal", "Maternal", "Whole assembly", "Reads", "Database recipe", "Source"]
num = lambda v: NR if v in ("–", "") else float(v)
rows = []
for r in src:
    s = r["Source"]; s = "This study" if "this study" in s else s.split(" — ")[0].replace("bioRxiv doi:10.1101/2025.07.12", "I002C preprint 2025, bioRxiv doi:10.1101/2025.07.12")
    s = {"Hansen 2026": "Hansen et al. Cell 2026 doi:10.1016/j.cell.2026.06.016", "Chu et al. 2025": "Chu et al. bioRxiv doi:10.1101/2025.08.01.667781", "Wang et al. 2025": "Wang et al. GPB 2025 doi:10.1093/gpbjnl/qzaf118"}.get(s, s)
    rows.append([r["Assembly"].replace("KOREF1 (this study)", "KOREF1-G-TTAGGA"), r["k-mer database"], "not stated" if r["k"] == "n.s." else int(r["k"]), num(r["Paternal"]), num(r["Maternal"]), num(r["Whole assembly"]), r["Reads"], r["Recipe"], s])
LOU = "Lou et al. Cell Discovery 2026 doi:10.1038/s41421-026-00940-2"
for a, k, p, m in (("Chinese twin C33", 31, 69.67, 71.86), ("Chinese twin C33", 21, 75.56, 81.08), ("Chinese twin C35", 31, 69.15, 71.51), ("Chinese twin C35", 21, 75.33, 80.41), ("CN1 v1.0.1", 21, 63.17, 64.98)):
    rows.append([a, "Hybrid" if "twin" in a else "As published", k, p, m, NR, "Short paired-end reads + HiFi" if "twin" in a else "NR", "each >1 (binary set)" if "twin" in a else "NR", LOU])
i = [k for k, r in enumerate(rows) if r[0] == "I002C"]; assert len(i) == 1; i = i[0]
rows.insert(i + 1, [rows[i][0], "Hybrid", 31, NR, NR, 70.16, *rows[i][6:]]); rows[i][5] = 82.64
fix = {"following T2T-CHM13 protocol (exact meryl recipe not in main text)": "following the T2T-CHM13 protocol", "as above": "as T2T-YAO v2.0, k = 31", "legacy": ">1, divide-round, union-max (legacy)"}
for r in rows: r[7] = fix.get(r[7], r[7]); r[6] = r[6].replace("PacBio HiFi (~30-35x; exact coverage not stated in Table 1)", "PacBio HiFi")
NB = ["NR, not reported. Values of other assemblies are as published and were not recomputed.",
      "For I002C, the whole-assembly values are those of its haploid assembly, and its per-haplotype k = 31 values are shown only in Figure S9 of the preprint.",
      "KOREF1-G-TTAGGA QVs were computed with Merqury from unprocessed reads. The hybrid database is the union-sum of Illumina and HiFi k-mers, each filtered to count > 1, as for HG002 Q100 v1.1. The HiFi-only database contains all HiFi k-mers.",
      "Legacy recipe: per-platform k-mers with count > 1, HiFi counts rescaled to short-read depth, union-max. Direct comparison is valid only between rows with the same k and the same recipe."]
w("Supplementary_Table_8b.tsv", Hb, rows, NB)
print("\n".join("\t".join(map(str, r)) for r in ROWS)); print(); print("\n".join("\t".join(map(str, r)) for r in rows))
