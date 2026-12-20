#!/usr/bin/env python3
"""Figure: OpGen (SpeI) single-molecule evidence at the 11 KOREF1 rDNA arrays.

A  SpeI map of one 45S unit (KY962518.1) and site density inside arrays vs 200 kb flanks.
B  Fragment sizes in molecules carrying the rDNA signature run (>= 4 units) vs in-silico unit fragments.
C  Per array: flank-array junction molecules (distal / proximal side), spanning molecules.
D  Per array: assembled length vs single-molecule lower bound (farthest matched site inside the array
   reached by a uniquely placed flank-anchored molecule).
Writes results/figures/FigSx_OpGen_rDNA.{pdf,svg,tiff,png}.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "/path/to/KOREF/10_Shared/17_CodeLib/figure_style")
from grnar_style import COL, OKABE_ITO, apply_style, panel_label, save_fig  # noqa: E402

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
T = D / "results/tables"
ORDER = ["chr13", "chr14", "chr15", "chr21", "chr22"]


def label(r):
    return f"{r['parent']} {r['chrom']}" + (" (2)" if r["array_id"] == "hap1__chr22_6685133_6962898" else "")


def main():
    apply_style()
    summ = pd.read_csv(T / "opgen_rdna_array_summary.tsv", sep="\t")
    dig = pd.read_csv(T / "opgen_rdna_unit_digest.tsv", sep="\t")
    frag = pd.read_csv(T / "opgen_rdna_signature_fragment_sizes.tsv", sep="\t")
    js = pd.read_json(T / "opgen_rdna_summary.json", typ="series")
    summ["lab"] = [label(r) for _, r in summ.iterrows()]
    summ["k"] = [(0 if p == "pat" else 1, ORDER.index(c), s) for p, c, s in zip(summ.parent, summ.chrom, summ.start)]
    summ = summ.sort_values("k").reset_index(drop=True)
    dig = dig.set_index("array_id").loc[summ.array_id].reset_index()

    fig = plt.figure(figsize=(COL["double"], 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.55, wspace=0.32)

    # A: unit map + densities
    ax = fig.add_subplot(gs[0, 0])
    ud = js["unit_digest"]
    Lu = ud["length_bp"] / 1000
    ax.add_patch(plt.Rectangle((0, 2.6), Lu, 0.5, color=OKABE_ITO["purple"], alpha=0.35, lw=0))
    for s in ud["spei_sites_1based"]:
        ax.plot([s / 1000] * 2, [2.45, 3.25], color="black", lw=1)
    f1, f2 = ud["fragments_bp_circular"]
    ax.text(Lu / 2, 3.45, f"45S unit KY962518.1 ({Lu:.1f} kb): SpeI sites at "
            f"{ud['spei_sites_1based'][0]/1000:.1f} and {ud['spei_sites_1based'][1]/1000:.1f} kb\n"
            f"repeating fragments {f1/1000:.1f} + {f2/1000:.1f} kb", ha="center", va="bottom", fontsize=6)
    x = np.arange(len(dig))
    w = 0.27
    ax2 = ax.inset_axes([0.0, 0.0, 1.0, 0.52])
    ax2.bar(x - w, dig.sites_per_100kb_distal_200kb, w, color=OKABE_ITO["skyblue"], label="distal flank (200 kb)")
    ax2.bar(x, dig.sites_per_100kb_array, w, color=OKABE_ITO["purple"], label="array")
    ax2.bar(x + w, dig.sites_per_100kb_proximal_200kb, w, color=OKABE_ITO["blue"], label="proximal flank (200 kb)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(summ.lab, rotation=60, ha="right", fontsize=5.5)
    ax2.set_ylabel("SpeI sites / 100 kb", fontsize=6)
    ax2.set_ylim(0, 19)
    ax2.legend(fontsize=5.5, ncol=3, loc="upper left")
    ax.set_xlim(-1, Lu + 1)
    ax.set_ylim(-0.2, 4.3)
    ax.axis("off")
    panel_label(ax, "a", x=-0.08, y=0.98)

    # B: fragment sizes in signature molecules
    ax = fig.add_subplot(gs[0, 1])
    bins = np.arange(10, 42.01, 0.5)
    ax.hist(frag.size_kb, bins=bins, color=OKABE_ITO["grey"])
    for v in (f2 / 1000, f1 / 1000):
        ax.axvline(v, color=OKABE_ITO["vermillion"], lw=0.8, ls="--")
    ax.set_xlabel("fragment size in rDNA signature runs (kb)")
    ax.set_ylabel("fragments")
    sg = js["signature"]
    ax.text(0.98, 0.95, f"molecules with >=4-unit run: {int(js['sig_ge4'])}\n"
            f"fragment-shuffled control: {js['sig_ge4_shuffled_rate']*100:.3f}% vs {js['sig_ge4_rate']*100:.3f}%\n"
            f"red: in-silico 13.4 / 31.5 kb", transform=ax.transAxes, ha="right", va="top", fontsize=5.5,
            bbox=dict(fc="white", ec="none", pad=1))
    panel_label(ax, "b", x=-0.14, y=1.0)

    # C: junction / spanning counts
    ax = fig.add_subplot(gs[1, 0])
    y = np.arange(len(summ))[::-1]
    h = 0.38
    ax.barh(y + h / 2, summ.junction_distal_n, h, color=OKABE_ITO["skyblue"], label="distal junction (all best-placed)")
    ax.barh(y + h / 2, summ.junction_distal_unique_n, h, color=OKABE_ITO["blue"], label="distal, unique placement")
    ax.barh(y - h / 2, summ.junction_proximal_n, h, color="#F5C26B", label="proximal junction (all best-placed)")
    ax.barh(y - h / 2, summ.junction_proximal_unique_n, h, color=OKABE_ITO["orange"], label="proximal, unique placement")
    xmax = max(1, int(max(summ.junction_distal_n.max(), summ.junction_proximal_n.max())))
    for yy, n, nu, a, b in zip(y, summ.spanning_n, summ.spanning_unique_n, summ.junction_distal_n, summ.junction_proximal_n):
        if n:
            ax.text(max(a, b) + 0.8, yy, f"spanned: {n} ({nu} unique)", va="center", fontsize=5.5, color=OKABE_ITO["green"])
    ax.set_yticks(y)
    ax.set_yticklabels(summ.lab)
    ax.set_xlim(0, xmax * 1.3 + 1)
    ax.set_xlabel("OpGen molecules (flank-anchored, crossing into array)")
    ax.legend(fontsize=5.5, loc="upper center", ncol=2, bbox_to_anchor=(0.45, -0.16))
    panel_label(ax, "c", x=-0.2, y=1.0)

    # D: lower bounds
    ax = fig.add_subplot(gs[1, 1])
    ax.barh(y, summ.assembled_length_bp / 1000, 0.6, color=OKABE_ITO["purple"], alpha=0.3, label="assembled array")
    ax.barh(y, summ.lower_bound_bp_unique_max1 / 1000, 0.3, color=OKABE_ITO["purple"], label="lower bound (uniquely placed molecule)")
    for yy, lb, L in zip(y, summ.lower_bound_bp_unique_max1, summ.assembled_length_bp):
        ax.text(L / 1000 + 15, yy, f"{lb/1000:.0f} / {L/1000:.0f} kb", va="center", fontsize=5.5)
    ax.set_yticks(y)
    ax.set_yticklabels(summ.lab)
    ax.set_xlabel("array length (kb)")
    ax.set_xlim(0, summ.assembled_length_bp.max() / 1000 * 1.35)
    ax.legend(fontsize=5.5, loc="upper center", ncol=2, bbox_to_anchor=(0.45, -0.16))
    panel_label(ax, "d", x=-0.2, y=1.0)

    out = D / "results/figures"
    out.mkdir(parents=True, exist_ok=True)
    print(save_fig(fig, str(out / "FigSx_OpGen_rDNA")))


if __name__ == "__main__":
    main()
