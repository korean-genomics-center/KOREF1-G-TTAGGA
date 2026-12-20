#!/usr/bin/env python3
"""32 / KI_P_LC3: optically uninformative segments (no SpeI site / no Nt.BspQI label) in each acrocentric distal p-arm.

For every distal p-arm (p-ter .. first rDNA array start) report the largest SpeI fragment (in-silico, 1 kb smoothed,
the reference used for OpGen in 27) and the largest Nt.BspQI label-free interval (in-silico CMAP of 26), with the
CenSat satellite annotation overlapping that segment. A single optical molecule can only be anchored across such a
segment if it carries >= 3 matched sites on each side, i.e. it must be longer than the segment plus both anchors.
Output: results/tables/site_deserts_distal_arms.tsv
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

R = Path("/path/to/KOREF")
P1 = R / "20_Projects/P1_TTAGGA_Resource/analyses"
D = P1 / "32_OpticalMap_LC3_chr15"
SPEI = P1 / "27_OpGen_rDNA_Validation/work/refmap/diploid.SpeI.smooth1k.maligner.maps"
BSPQI = P1 / "26_OpticalMap_rDNA_Revalidation/work/diploid_cmap/diploid_NTBSPQI_0kb_0labels.cmap"
KEY = P1 / "26_OpticalMap_rDNA_Revalidation/work/diploid_cmap/diploid_NTBSPQI_0kb_0labels_key.txt"
ARRAYS = P1 / "26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv"
CENSAT = {"Hap1": R / "Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap1/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta.rm.cenSat.bed",
          "Hap2": R / "Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap2/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta.rm.cenSat.bed"}
ACRO = [f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)]
OPGEN_MAX = 2_242_407   # longest OpGen molecule (27 opgen.all.smooth1k.summary.json)


def main():
    a0 = {}
    for a in csv.DictReader(open(ARRAYS), delimiter="\t"):
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        a0[c] = min(a0.get(c, 10**12), int(a["start"]))
    spei = {}
    for line in open(SPEI):
        p = line.rstrip("\n").split("\t")
        if p[0] in a0:
            spei[p[0]] = np.concatenate([[0], np.cumsum([int(x) for x in p[3:]])])
    key = {}
    for line in open(KEY):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[0].isdigit():
            key[p[0]] = p[1]
    bsp = {}
    for line in open(BSPQI):
        if line.startswith("#"):
            continue
        p = line.split("\t", 6)
        c = key.get(p[0])
        if c in a0 and p[4] == "1":
            bsp.setdefault(c, []).append(float(p[5]))
    cs = {}
    for h, f in CENSAT.items():
        for line in open(f):
            if line.startswith("track"):
                continue
            p = line.rstrip("\n").split("\t")
            cs.setdefault(f"{p[0]}_{h}", []).append((int(p[1]), int(p[2]), p[3].split(",")[0].split("(")[0] + ("(" + p[3].split("(")[1].split(",")[0].rstrip(")") + ")" if "(" in p[3] else "")))

    def ann(c, s, e):
        x = [f"{n}:{max(a, s)/1e6:.2f}-{min(b, e)/1e6:.2f}" for a, b, n in cs.get(c, []) if a < e and b > s and min(b, e) - max(a, s) >= 20_000 and n != "ct"]
        return ";".join(x)

    rows = []
    for c in ACRO:
        L = a0[c]
        x = spei[c][(spei[c] > 0) & (spei[c] < L)]
        x = np.concatenate([[0], x, [L]])
        g = np.diff(x); i = int(np.argmax(g))
        y = np.array(sorted(v for v in bsp[c] if v < L))
        y = np.concatenate([[0], y, [L]])
        gb = np.diff(y); j = int(np.argmax(gb))
        rows.append({"contig": c, "parent": "pat" if c.endswith("Hap1") else "mat", "distal_len_bp": L,
                     "SpeI_sites": len(x) - 2, "largest_SpeI_gap_bp": int(g[i]), "largest_SpeI_gap": f"{x[i]/1e6:.3f}-{x[i+1]/1e6:.3f}",
                     "SpeI_gaps_ge_300kb": ";".join(f"{x[k]/1e6:.3f}-{x[k+1]/1e6:.3f}" for k in range(len(g)) if g[k] >= 300_000),
                     "SpeI_gap_censat": ann(c, int(x[i]), int(x[i + 1])),
                     "BspQI_labels": len(y) - 2, "largest_BspQI_gap_bp": int(gb[j]), "largest_BspQI_gap": f"{y[j]/1e6:.3f}-{y[j+1]/1e6:.3f}",
                     "BspQI_gaps_ge_300kb": ";".join(f"{y[k]/1e6:.3f}-{y[k+1]/1e6:.3f}" for k in range(len(gb)) if gb[k] >= 300_000),
                     "BspQI_gap_censat": ann(c, int(y[j]), int(y[j + 1]))})
    with open(D / "results/tables/site_deserts_distal_arms.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
