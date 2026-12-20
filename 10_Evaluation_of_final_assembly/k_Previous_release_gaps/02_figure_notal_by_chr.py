#!/usr/bin/env python3
"""
02_figure_notal_by_chr.py — stacked bars of KOREF1-G-TTAGGA sequence unaligned by
KOREF-S1 v2.1 (SyRI NOTAL) per chromosome and region class, paternal and maternal.

Input : results/tables/notal_chr_by_class_bp.tsv, results/tables/notal_by_region_class.tsv
Output: results/figures/FigSx_NOTAL_by_chr_class.{pdf,svg,tiff,png}
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.gridspec import GridSpec

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
sys.path.insert(0, f"{ROOT}/10_Shared/17_CodeLib/figure_style")
from grnar_style import apply_style, save_fig, COL, OKABE_ITO, panel_label  # noqa: E402

apply_style()
CLASSES = ["rDNA", "CenSat", "AcroPArm", "SD", "TeloSubtelo", "Other"]
LABEL = {"rDNA": "rDNA", "CenSat": "Centromeric satellite", "AcroPArm": "Acrocentric p-arm (non-sat.)",
         "SD": "Segmental duplication", "TeloSubtelo": "Telomere/subtelomere (≤500 kb)",
         "Other": "Other / unique"}
COLOR = {"rDNA": OKABE_ITO["vermillion"], "CenSat": OKABE_ITO["blue"], "AcroPArm": OKABE_ITO["purple"],
         "SD": OKABE_ITO["orange"], "TeloSubtelo": OKABE_ITO["green"], "Other": OKABE_ITO["grey"]}
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
HAP = [("hap1", "Paternal (hap1)"), ("hap2", "Maternal (hap2)")]

chr_df = pd.read_csv(f"{A}/results/tables/notal_chr_by_class_bp.tsv", sep="\t")
cls_df = pd.read_csv(f"{A}/results/tables/notal_by_region_class.tsv", sep="\t")

fig = plt.figure(figsize=(COL["double"], 3.9))
gs = GridSpec(3, 1, height_ratios=[1, 1, 0.62], hspace=0.55, figure=fig)
ymax = chr_df[CLASSES].sum(axis=1).max() / 1e6 * 1.12
x = range(len(CHROMS))
for row, (hap, title) in enumerate(HAP):
    ax = fig.add_subplot(gs[row])
    d = chr_df[chr_df.hap == hap].set_index("chrom").reindex(CHROMS).fillna(0)
    bottom = [0.0] * len(CHROMS)
    for k in CLASSES:
        v = (d[k] / 1e6).tolist()
        ax.bar(x, v, bottom=bottom, width=0.75, color=COLOR[k], label=LABEL[k], linewidth=0)
        bottom = [b + y for b, y in zip(bottom, v)]
    for i, c in enumerate(CHROMS):
        if c not in set(chr_df[chr_df.hap == hap].chrom):
            ax.text(i, 0.6, "n/a", ha="center", va="bottom", fontsize=5, color="#666666")
    ax.set_xlim(-0.6, len(CHROMS) - 0.4)
    ax.set_ylim(0, ymax)
    ax.set_xticks(list(x))
    ax.set_xticklabels([c.replace("chr", "") for c in CHROMS])
    ax.set_ylabel("Unaligned (Mb)")
    tot = d[CLASSES].to_numpy().sum() / 1e6
    n = int(d["n_syri_NOTAL_records"].sum())
    ax.set_title(f"{title}: {n} regions, {tot:.1f} Mb", loc="left", fontweight="normal")
    if row == 0:
        panel_label(ax, "a", x=-0.07)
        ax.legend(ncol=6, loc="lower left", bbox_to_anchor=(0.0, 1.16), fontsize=6,
                  handlelength=1.0, columnspacing=0.8, borderaxespad=0)
ax.set_xlabel("Chromosome")

# panel b: haplotype-level composition (100 % stacked)
axb = fig.add_subplot(gs[2])
for j, (hap, title) in enumerate(HAP):
    d = cls_df[cls_df.hap == hap].set_index("region_class").reindex(CLASSES)
    left = 0.0
    for k in CLASSES:
        p = d.loc[k, "pct_of_NOTAL"]
        axb.barh(j, p, left=left, color=COLOR[k], height=0.62, linewidth=0)
        if p >= 4:
            axb.text(left + p / 2, j, f"{p:.1f}%", ha="center", va="center", fontsize=5.5,
                     color="white" if k in ("CenSat", "rDNA", "Other") else "black")
        left += p
axb.set_yticks([0, 1])
axb.set_yticklabels(["Paternal", "Maternal"])
axb.invert_yaxis()
axb.set_xlim(0, 100)
axb.set_xlabel("Share of unaligned sequence (%)")
panel_label(axb, "b", x=-0.07)

save_fig(fig, f"{A}/results/figures/FigSx_NOTAL_by_chr_class")
print("written")
