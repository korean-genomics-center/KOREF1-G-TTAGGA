#!/usr/bin/env python3
"""Rebuild the Table S4 per-tool error-region catalogue with the run-02 (SecPhase) Flagger rows.

Old catalogue (submitted, 2,510 rows):
  manuscript/publication/Tables/Supplementary/SupplementaryTable_QC_ErrorRegions.tsv
  (the persisted copy of /tmp/koref_st5_error_regions.tsv; identical row count and the
   annotated sibling SupplementaryTable_QC_ErrorRegions_annotated.tsv gives 619 rows with genes).
Flagger rows = non-Hap blocks of the ONT Flagger BED, split by haplotype exactly as
analyses/22 figure_utils_run02.load_flagger_bed does (sex chromosome without _Hap suffix:
chrY -> hap1, chrX -> hap2), in BED file order, chrom name kept as in the BED.

Step 1 validates that the old Flagger rows equal the orig ONT BED non-Hap blocks.
Step 2 replaces them with the run-02 rows; CRAQ / VerityMap / NucFlag rows are unchanged.
Writes work/catalogue_old.tsv (copy) and work/catalogue_run02.tsv.
"""
import csv
from pathlib import Path

R = Path("/path/to/KOREF")
P1 = R / "20_Projects/P1_TTAGGA_Resource"
OLD = P1 / "manuscript/publication/Tables/Supplementary/SupplementaryTable_QC_ErrorRegions.tsv"
ONT = {
    "orig": [R / f"Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Flagger/ONT_10kb_QV15/final_flagger_prediction.Hap{h}.bed" for h in (1, 2)],
    "run02": [P1 / "analyses/02_Flagger_Secphase_Evaluation/flagger/ONT_10kb_QV15/final_flagger_prediction.bed"] * 2,
}
SEX = {1: "chrY", 2: "chrX"}
WORK = P1 / "analyses/29_ErrorContext_Recompute/work"
COLS = ["tool", "haplotype", "chrom", "start", "end", "error_type", "size_bp"]


def flagger_rows(run):
    out = []
    for h in (1, 2):
        for line in open(ONT[run][h - 1]):
            p = line.rstrip("\n").split("\t")
            if not p[0].startswith("chr"):
                continue
            if not (p[0] == SEX[h] or p[0].endswith(f"_Hap{h}")):
                continue
            if p[3] == "Hap":
                continue
            s, e = int(p[1]), int(p[2])
            out.append(dict(tool="Flagger", haplotype=f"hap{h}", chrom=p[0], start=str(s), end=str(e),
                            error_type=p[3], size_bp=str(e - s)))
    return out


def key(r):
    return tuple(r[c] for c in COLS)


old = list(csv.DictReader(open(OLD), delimiter="\t"))
old_fl = [r for r in old if r["tool"] == "Flagger"]
orig_fl = flagger_rows("orig")
assert [key(r) for r in old_fl] == [key(r) for r in orig_fl], "old Flagger rows != orig ONT non-Hap blocks"
print(f"validated: {len(old_fl)} old Flagger rows == orig ONT non-Hap blocks")

new_fl = flagger_rows("run02")
so, sn = set(map(key, old_fl)), set(map(key, new_fl))
print(f"run02 Flagger rows: {len(new_fl)}; shared {len(so & sn)}, removed {len(so - sn)}, added {len(sn - so)}")
new = new_fl + [r for r in old if r["tool"] != "Flagger"]   # Flagger block first, as in the submitted table

for name, rows in (("catalogue_old.tsv", old), ("catalogue_run02.tsv", new)):
    with open(WORK / name, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tot = sum(int(r["size_bp"]) for r in rows)
    print(f"{name}: {len(rows)} rows, {tot:,} bp")
with open(WORK / "flagger_rows_changed.tsv", "w") as fo:
    fo.write("status\t" + "\t".join(COLS) + "\n")
    for k in sorted(so - sn):
        fo.write("removed\t" + "\t".join(k) + "\n")
    for k in sorted(sn - so):
        fo.write("added\t" + "\t".join(k) + "\n")
