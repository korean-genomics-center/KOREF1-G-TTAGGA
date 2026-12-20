#!/usr/bin/env python3
"""Regenerate Figure 13: Bionano consensus-map alignments at the 11 KOREF1 rDNA arrays.

One panel per array (left column paternal/hap1, right column maternal/hap2). Each distinct consensus
map placed on that array by the single joint diploid alignment (conf >= threshold) is drawn as a bar
over its aligned reference span; the unaligned remainder of the map is drawn as a dashed line in the
direction it extends. Colour = flank anchoring class.

Reads results/tables/rdna_array_summary.tsv, rdna_array_alignments.tsv (from 02_rdna_array_anchoring.py)
and the CenSat BEDs / in-silico diploid CMAP. Writes results/figures/FigS8_rDNA_opticalmap_consensus.{pdf,png,svg,tiff}.
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, "/path/to/KOREF/10_Shared/17_CodeLib/figure_style")
from grnar_style import COL, OKABE_ITO, apply_style, save_fig  # noqa: E402

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation")
sys.path.insert(0, str(D / "scripts"))
import importlib.util  # noqa: E402
spec = importlib.util.spec_from_file_location("anch", D / "scripts/02_rdna_array_anchoring.py")
anch = importlib.util.module_from_spec(spec); spec.loader.exec_module(anch)

C_SPAN = OKABE_ITO["green"]
C_ONE = OKABE_ITO["blue"]
C_INT = OKABE_ITO["grey"]
C_RDNA = OKABE_ITO["purple"]
C_SAT = "#BBBBBB"
C_MSPAN = OKABE_ITO["black"]
C_MONE = OKABE_ITO["vermillion"]


def rtsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tiling_text(t):
    if t["strict_path"] == "True":
        n = t["strict_path_n"]
        head = f"strict tiling: complete ({n} mol.)"
        if "," in t["compatible_k_units"]:
            head += ", length not fixed"
    elif t["strict_break"].startswith("gap"):
        head = "strict tiling: broken (gap shaded)"
    else:
        head = "strict tiling: not linked (no shared non-periodic label)"
    lo, hi = t["compatible_len_min_bp"], t["compatible_len_max_bp"]
    if lo.startswith(">="):
        rng = f"\u2265{int(lo[2:]) / 1e3:.0f} kb"
    elif hi == "unbounded":
        rng = f"\u2265{int(lo) / 1e3:.0f} kb"
    elif hi == lo:
        rng = f"{int(lo) / 1e3:.0f} kb only"
    else:
        rng = f"{int(lo) / 1e3:.0f}\u2013{int(hi) / 1e3:.0f} kb"
    return f"{head}; compatible {rng}"


def main():
    apply_style()
    summ = rtsv(D / "results/tables/rdna_array_summary.tsv")
    alns = rtsv(D / "results/tables/rdna_array_alignments.tsv")
    censat = {h: anch.read_censat(p) for h, p in anch.CENSAT.items()}
    by = defaultdict(list)
    for r in alns:
        by[r["array_id"]].append(r)
    mols = defaultdict(list)
    for r in rtsv(D / "results/tables/rdna_molecule_alignments.tsv"):
        if r["chrom_unique"] == "True":
            mols[r["array_id"]].append(r)

    import gzip
    import numpy as np
    dep = defaultdict(list)
    with gzip.open(D / "results/tables/rdna_depth_1kb.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            dep[r["array_id"]].append((int(r["bin_start"]), float(r["depth_best_weighted"]),
                                       int(r["depth_chrom_unique"]), int(r["depth_strict"])))
    tiling = {r["array_id"]: r for r in rtsv(D / "results/tables/rdna_tiling_summary.tsv")}
    import json
    gmean = json.loads((D / "results/tables/tiling_summary.json").read_text())["genome_mean_depth_best"]

    pat = [s for s in summ if s["parent"] == "pat"]
    mat = [s for s in summ if s["parent"] == "mat"]
    nrow = max(len(pat), len(mat))
    fig = plt.figure(figsize=(COL["double"], 2.05 * nrow + 0.7))
    gs = fig.add_gridspec(nrow, 2, hspace=0.62, wspace=0.12)
    axes, daxes = [], []
    for i in range(nrow):
        ra, rd = [], []
        for c in range(2):
            sg = gs[i, c].subgridspec(2, 1, height_ratios=[3.0, 1.0], hspace=0.06)
            a_ = fig.add_subplot(sg[0]); ra.append(a_); rd.append(fig.add_subplot(sg[1], sharex=a_))
        axes.append(ra); daxes.append(rd)

    for col, group in enumerate((pat, mat)):
        for i in range(nrow):
            ax = axes[i][col]
            dax = daxes[i][col]
            if i >= len(group):
                ax.axis("off"); dax.axis("off")
                continue
            s = group[i]
            a0, a1, L = int(s["array_start"]), int(s["array_end"]), int(s["array_len_bp"])
            pad = max(150_000, int(0.3 * L))
            x0, x1 = a0 - pad, a1 + pad
            hap = "hap1" if s["parent"] == "pat" else "hap2"
            # CenSat track
            for cs, ce, lab in censat[hap][s["chrom"]]:
                if ce < x0 or cs > x1 or lab == "ct":
                    continue
                ax.add_patch(Rectangle((max(cs, x0) / 1e6, 0.0), (min(ce, x1) - max(cs, x0)) / 1e6, 0.5,
                                       facecolor=C_RDNA if lab == "rDNA" else C_SAT, edgecolor="none"))
            ax.axvspan(a0 / 1e6, a1 / 1e6, color=C_RDNA, alpha=0.08, lw=0)
            # single molecules (chromosome-unique best placements): all spanning + 3 deepest per side
            ms = mols[s["array_id"]]
            span = sorted([m for m in ms if m["spans_array"] == "True"], key=lambda m: int(m["ref_start"]))
            dj = sorted([m for m in ms if m["distal_junction"] == "True" and m["spans_array"] != "True"],
                        key=lambda m: -int(m["array_overlap_bp"]))[:3]
            pj = sorted([m for m in ms if m["proximal_junction"] == "True" and m["spans_array"] != "True"],
                        key=lambda m: -int(m["array_overlap_bp"]))[:3]
            y = 0.75
            for m, col_m in [(m, C_MSPAN) for m in span] + [(m, C_MONE) for m in dj + pj]:
                ax.plot([max(int(m["ref_start"]), x0) / 1e6, min(int(m["ref_end"]), x1) / 1e6], [y, y],
                        color=col_m, lw=1.1, solid_capstyle="butt")
                y += 0.28
            ybase = y + 0.15
            # consensus-map alignments overlapping the array (one lane per record), sorted by start
            rows = sorted([r for r in by[s["array_id"]] if int(r["array_overlap_bp"]) > 0],
                          key=lambda r: int(r["ref_start"]))
            for k, r in enumerate(rows):
                y = ybase + k * 0.9
                rs, re_ = int(r["ref_start"]), int(r["ref_end"])
                d_a, p_a = r["distal_anchored"] == "True", r["proximal_anchored"] == "True"
                c = C_SPAN if (d_a and p_a) else (C_ONE if (d_a or p_a) else C_INT)
                lo, hi = int(r["unaligned_overhang_toward_lower_bp"]), int(r["unaligned_overhang_toward_higher_bp"])
                for xa, xb in ((rs - lo, rs), (re_, re_ + hi)):
                    if xb > xa:
                        ax.plot([max(xa, x0) / 1e6, min(xb, x1) / 1e6], [y + 0.3] * 2, ls=(0, (2, 1.5)), lw=0.6, color=c)
                ax.add_patch(Rectangle((max(rs, x0) / 1e6, y), (min(re_, x1) - max(rs, x0)) / 1e6, 0.6,
                                       facecolor=c, edgecolor="black", lw=0.3))
                amb = "*" if r["same_query_segment_also_aligned_to"] else ""
                txt = f"map {r['map_id']}{amb} (conf {float(r['confidence']):.0f})"
                if r["implied_array_len_bp"]:
                    txt += f"; map-implied array {int(r['implied_array_len_bp'])/1e3:.0f} kb"
                xt = max(rs, x0) / 1e6
                ax.text(xt + (x1 - x0) / 1e6 * 0.005, y + 0.3, txt, fontsize=5, va="center", ha="left",
                        color="white" if c != C_INT else "black")
            if not rows:
                sec = s["secondary_only_maps"]
                note = ("no consensus map best-placed on this array (conf \u2265 12)" +
                        (f"\nsecondary placements only: {sec.replace(',', ', ')}" if sec else ""))
                ax.text((x0 + x1) / 2e6, ybase + 0.55, note,
                        ha="center", va="center", fontsize=5.5, color="#555555", style="italic")
            nl = max(1.3, len(rows))
            ax.set_ylim(-0.1, ybase + nl * 0.9 + 0.1)
            ax.set_xlim(x0 / 1e6, x1 / 1e6)
            ax.set_yticks([])
            lbu = int(s["mol_lower_bound_chrU_bp"])
            ax.set_title(f"{s['chrom']} {s['parent']} \u2014 assembled rDNA array {L/1e3:.0f} kb; {s['n_maps_overlapping']} consensus map(s)\n"
                         f"molecules: {s['mol_span_chrU']} spanning; junctions {s['mol_distal_junction_chrU']} distal / "
                         f"{s['mol_proximal_junction_chrU']} proximal; one-sided depth \u2265{lbu/1e3:.0f} kb\n"
                         + tiling_text(tiling[s["array_id"]]),
                         fontsize=6, fontweight="normal", loc="left")
            ax.tick_params(labelsize=5.5, labelbottom=False)
            # depth track
            dd = np.array(dep[s["array_id"]])
            xs = dd[:, 0] / 1e6
            dax.fill_between(xs, dd[:, 1], step="post", color="#CCCCCC", lw=0, label="all best placements")
            dax.step(xs, dd[:, 2], where="post", color="black", lw=0.5, label="chromosome-unique")
            dax.step(xs, dd[:, 3], where="post", color=OKABE_ITO["blue"], lw=0.6, label="placement-unique (strict)")
            dax.axhline(gmean, color=OKABE_ITO["vermillion"], ls="--", lw=0.5)
            dax.axvspan(a0 / 1e6, a1 / 1e6, color=C_RDNA, alpha=0.08, lw=0)
            ymax = max(5.0, float(np.percentile(dd[:, 1], 99)) * 1.1)
            dax.set_ylim(0, ymax)
            dax.set_ylabel("depth", fontsize=5.5, labelpad=1)
            dax.tick_params(labelsize=5)
            t = tiling[s["array_id"]]
            if t["strict_break"].startswith("gap"):
                g0, g1 = [int(x) for x in t["strict_break"].split()[1].split("-")]
                dax.axvspan(g0 / 1e6, max(g1, g0 + 3000) / 1e6, color=OKABE_ITO["vermillion"], alpha=0.5, lw=0)
            dax.set_xlim(x0 / 1e6, x1 / 1e6)
            if i == len(group) - 1:
                dax.set_xlabel(f"{s['chrom']}_{'Hap1' if hap=='hap1' else 'Hap2'} position (Mb)", fontsize=6)
    axes[0][0].text(0, 1.55, "Paternal (hap1)", transform=axes[0][0].transAxes, fontsize=8, fontweight="bold")
    axes[0][1].text(0, 1.55, "Maternal (hap2)", transform=axes[0][1].transAxes, fontsize=8, fontweight="bold")
    handles = [Patch(facecolor=C_RDNA, label="CenSat rDNA array"), Patch(facecolor=C_SAT, label="other CenSat satellite"),
               Patch(facecolor=C_SPAN, edgecolor="black", lw=0.3, label="consensus map anchored in both flanks"),
               Patch(facecolor=C_ONE, edgecolor="black", lw=0.3, label="anchored in one flank (≥20 kb, ≥3 labels)"),
               Patch(facecolor=C_INT, edgecolor="black", lw=0.3, label="not flank-anchored"),
               Line2D([0], [0], ls=(0, (2, 1.5)), lw=0.6, color="black", label="unaligned part of consensus map"),
               Line2D([0], [0], ls="none", label="* same map segment also aligned to another array"),
               Line2D([0], [0], color=C_MSPAN, lw=1.1, label="single molecule spanning the array (flank to flank)"),
               Line2D([0], [0], color=C_MONE, lw=1.1, label="flank-anchored single molecule (3 deepest per side)"),
               Patch(facecolor="#CCCCCC", label="depth: all best molecule placements"),
               Line2D([0], [0], color="black", lw=0.5, label="depth: chromosome-unique"),
               Line2D([0], [0], color=OKABE_ITO["blue"], lw=0.6, label="depth: placement-unique (strict)"),
               Line2D([0], [0], color=OKABE_ITO["vermillion"], ls="--", lw=0.5, label="genome-wide mean depth"),
               Patch(facecolor=OKABE_ITO["vermillion"], alpha=0.5, label="strict tiling gap")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=6, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(left=0.05, right=0.99, top=0.965, bottom=0.075)
    out = D / "results/figures"
    out.mkdir(parents=True, exist_ok=True)
    for p in save_fig(fig, "FigS8_rDNA_opticalmap_consensus", outdir=str(out)):
        print(p)


if __name__ == "__main__":
    main()
