#!/usr/bin/env python3
"""known_issues_v2.hap{1,2}.bed = analysis-22 loci BED rows (unchanged) + low_confidence_placement intervals.

Coordinates are per-haplotype FASTA names (hap1 = paternal; chr13 in hap1 = chr13_Hap1 in the
diploid FASTA). Intervals verified against analyses/21_rDNA_CopyNumber/results/chr13_chr22_check
(README 'Affected coordinates' + evidence_table.tsv) and the analysis-27 OpGen addendum:
  hap1 chr13:0-2,588,786        restored distal p-arm, reduced unique-read support, chimeric-like
  hap1 chr22:4,228,000-4,445,000 unsupported join proximal of the first rDNA array
New rows keep the 16-column analysis-22 layout: name = low_confidence_placement (known-issue
class), locus_id = KI_P_LC1/2, every column that has no defined value for these rows = '.'.
Rows are ordered by chromosome (analysis-22 order), start, end.
"""
from pathlib import Path

P1 = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource")
SRC = P1 / "analyses/22_Flagger_SecPhase_KnownIssues/results/tables/known_issues"
OUT = P1 / "analyses/29_ErrorContext_Recompute/results/tables"
LC = {1: [("chr13", 0, 2588786, "KI_P_LC1"), ("chr15", 0, 2395397, "KI_P_LC3"), ("chr22", 4228000, 4445000, "KI_P_LC2")], 2: []}
# 2026-12-11: KI_P_LC3 (pat chr15 distal p-arm, to the first rDNA array) added after analysis 30; output renamed v3 (v2 kept)
FAI = {h: Path(f"/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta.fai") for h in (1, 2)}
ORDER = {f"chr{i}": i for i in range(1, 23)}
ORDER.update(chrX=23, chrY=24)

for h in (1, 2):
    lines = open(SRC / f"known_issues.hap{h}.loci.bed").read().splitlines()
    header, rows = lines[0], [l.split("\t") for l in lines[1:]]
    ncol = len(header.split("\t"))
    assert all(len(r) == ncol for r in rows)
    clen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI[h])} if FAI[h].exists() else {}
    for c, s, e, lid in LC[h]:
        if clen:
            assert c in clen and e <= clen[c], (c, e)
        r = ["."] * ncol
        r[0], r[1], r[2], r[3], r[5], r[6] = c, str(s), str(e), "low_confidence_placement", ".", lid
        rows.append(r)
    rows.sort(key=lambda r: (ORDER[r[0]], int(r[1]), int(r[2])))
    with open(OUT / f"known_issues_v3.hap{h}.bed", "w") as fo:
        fo.write(header + "\n")
        for r in rows:
            fo.write("\t".join(r) + "\n")
    print(f"hap{h}: {len(lines) - 1} analysis-22 loci + {len(LC[h])} low_confidence_placement = {len(rows)} rows")
