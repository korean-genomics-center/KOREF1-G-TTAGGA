#!/usr/bin/env python3
"""
Figure 17 — KOREF1 VerityMap satellite-array read concordance,
native "% deviated reads vs position" track, per chromosome.

Two-page figure, ONE PAGE PER HAPLOTYPE (p1 Hap1 paternal, p2 Hap2 maternal).
Each page: a 6x4 grid of chromosomes. Each cell mirrors VerityMap's native
reporting plot plus a satellite-family annotation track:
  - thin top strip = cenSat satellite arrays coloured by family
    (α-satellite HOR / HSat1 / HSat2-3 / β / γ), with the centromere shaded;
  - main track = % deviated reads (VerityMap rare-k-mer distance, 200 bp windows)
    along the assembly; dashed line = the 20% calling threshold. Spikes mark
    residual read-support uncertainty (concentrated in acrocentric / large HSat
    arrays). Per-chromosome concordant % (= 100 − flagged bp / array bp) is
    annotated top-right.

VerityMap evaluates only the satellite arrays (SD / rDNA / monomeric / mixed
excluded); elsewhere the track is empty by design.
"""
import sys
from pathlib import Path
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.backends.backend_pdf import PdfPages

sys.path.append("/path/to/KOREF/Manuscript")
from figure_utils import (                                    # noqa: E402
    hap_path, fasta_lengths_from_fai, load_bed3, ANNOT_COLOR,
)

sys.path.insert(0, "/path/to/KOREF/Manuscripts/Figures/_style")
from grnar_style import COL, save_fig                         # noqa: E402
from grnar_style import apply_style                           # noqa: E402

apply_style()
HERE = Path(__file__).resolve().parent
LOG_DIR = HERE / "logs"

VM_DIR = Path("/path/to/KOREF/Results/KOREF_Genomics/Assembly_QC/VerityMap")
CENSAT = ("/path/to/KOREF/Results/KOREF_Assembly/Repeat_Annotation/"
          "Centromere_Annotation/AlphaAnnotation/Hap{hap}/"
          "FinalASM.KOREF_S1.Trio_Specific.hap{hap}.Reordered.fasta.rm.cenSat.bed")

HAP_PARENT = {1: "Paternal", 2: "Maternal"}
HAP_SEX = {1: "chrY", 2: "chrX"}
THRESH = 20.0   # VerityMap MIN_AF calling threshold (% deviated reads)

FAM_ORDER = ["alpha", "HSat1", "HSat23", "bsat", "gsat"]
FAM_COL = {"alpha": "#3B6CB7", "HSat1": "#33A02C", "HSat23": "#FF7F00",
           "bsat": "#6A3D9A", "gsat": "#8C6D31"}
FAM_LABEL = {"alpha": "α-satellite HOR", "HSat1": "HSat1", "HSat23": "HSat2/3",
             "bsat": "β-satellite", "gsat": "γ-satellite"}
DEV_COL = "#C0392B"          # % deviated track / spikes
CEN_COL = ANNOT_COLOR["centr"]

FS_TITLE, FS_PANEL, FS_CHR, FS_TICK, FS_AXIS, FS_LEG, FS_LEGT = 9, 9, 5.0, 4.5, 7.5, 6, 6.5
FS_PCT, FS_MB = 6.2, 4.6
HAPCOL = {1: "#CD313A", 2: "#0047A0"}


def fam_of(label):
    if label.startswith(("hor", "dhor")):
        return "alpha"
    if label.startswith("HSat1"):
        return "HSat1"
    if label.startswith("HSat2") or label.startswith("HSat3"):
        return "HSat23"
    if label.startswith("bSat"):
        return "bsat"
    if label.startswith("gSat"):
        return "gsat"
    return None


def load_censat_families(hap):
    out = defaultdict(list)
    with open(CENSAT.format(hap=hap)) as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            fam = fam_of(p[3])
            if fam is None:
                continue
            try:
                out[p[0]].append((int(p[1]), int(p[2]), fam))
            except ValueError:
                continue
    return out


def _merge(ivs):
    ivs = sorted(ivs)
    m = []
    for s, e in ivs:
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    return m


def load_array_bp(hap):
    ivs = defaultdict(list)
    with open(VM_DIR / f"censat_hap{hap}" / "region.bed") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                try:
                    ivs[p[0]].append((int(p[1]), int(p[2])))
                except ValueError:
                    pass
    return {c: sum(e - s for s, e in _merge(v)) for c, v in ivs.items()}


def load_flag_bp(hap):
    raw = defaultdict(list)
    f = VM_DIR / f"censat_hap{hap}" / "veritymap_out" / "region_kmers_dist_diff.bed"
    with open(f) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3 or ":" not in p[0]:
                continue
            chrom, coords = p[0].split(":")
            g0 = int(coords.split("-")[0])
            try:
                raw[chrom].append((g0 + int(p[1]), g0 + int(p[2])))
            except ValueError:
                pass
    return {c: sum(e - s for s, e in _merge(v)) for c, v in raw.items()}


def load_dev_track(hap):
    """chr -> [(genome_pos, pct_deviated)] per 200 bp flagged window."""
    out = defaultdict(list)
    f = VM_DIR / f"censat_hap{hap}" / "veritymap_out" / "region_errors.tsv"
    with open(f) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 5 or ":" not in p[0]:
                continue
            chrom, coords = p[0].split(":")
            g0 = int(coords.split("-")[0])
            try:
                pos = g0 + int(p[1])
                dev, tot = float(p[2]), float(p[4])
            except ValueError:
                continue
            if tot > 0:
                out[chrom].append((pos, dev / tot * 100.0))
    return out


def draw_cell(ax_fam, ax_trk, chrname, chrlen, fams, centr_rows, dev_pts,
              concord_pct, conc_mb, arr_mb, hapcol, show_x):
    # ── family strip + centromere shade + chr label ──
    ax_fam.set_xlim(0, chrlen); ax_fam.set_ylim(0, 1)
    ax_fam.set_facecolor("#F2F2F2")
    for cr in centr_rows:
        ax_fam.add_patch(mpatches.Rectangle((cr[0], 0), cr[1] - cr[0], 1,
                         fc=CEN_COL, ec="none", alpha=0.55, zorder=1))
    for s, e, fam in fams:
        ax_fam.add_patch(mpatches.Rectangle((s, 0), max(e - s, chrlen / 400.0), 1,
                         fc=FAM_COL[fam], ec="none", zorder=2))
    ax_fam.set_xticks([]); ax_fam.set_yticks([])
    for sp in ax_fam.spines.values():
        sp.set_visible(False)
    ax_fam.text(0.0, 1.30, chrname, transform=ax_fam.transAxes, ha="left",
                va="bottom", fontsize=FS_CHR, fontweight="bold", color="black",
                clip_on=False, zorder=5)

    # ── % deviated track ──
    ax_trk.set_xlim(0, chrlen); ax_trk.set_ylim(0, 105)
    ax_trk.axhline(THRESH, color="#888888", lw=0.4, ls=(0, (3, 2)), zorder=1)
    if dev_pts:
        xs = [p[0] for p in dev_pts]; ys = [p[1] for p in dev_pts]
        ax_trk.vlines(xs, 0, ys, color=DEV_COL, lw=0.35, alpha=0.55, zorder=2)
        ax_trk.scatter(xs, ys, s=1.2, color=DEV_COL, edgecolor="none",
                       zorder=3, rasterized=True)
    if not np.isnan(concord_pct):
        ax_trk.text(0.985, 0.97, f"{concord_pct:.1f}%", transform=ax_trk.transAxes,
                    ha="right", va="top", fontsize=FS_PCT, fontweight="bold",
                    color=hapcol, zorder=5)
        ax_trk.text(0.985, 0.66, f"({conc_mb:.2f}/{arr_mb:.2f} Mb)",
                    transform=ax_trk.transAxes, ha="right", va="top",
                    fontsize=FS_MB, color="black", zorder=5)
    for sp in ax_trk.spines.values():
        sp.set_linewidth(0.4)
    ax_trk.set_yticks([0, 50, 100])
    ax_trk.tick_params(axis="y", labelsize=FS_TICK, length=1.8, pad=1)
    if show_x:
        ax_trk.set_xticks([0, chrlen])
        ax_trk.set_xticklabels(["0", f"{chrlen/1e6:.0f}"], fontsize=FS_TICK)
        ax_trk.tick_params(axis="x", length=1.8, pad=1)
    else:
        ax_trk.set_xticks([])
        ax_trk.tick_params(axis="x", bottom=False, labelbottom=False)


def draw_block(fig, cell, hap, letter):
    """Draw one haplotype block (6x4 chromosome grid) into a SubplotSpec cell."""
    clen = {c: L for c, L in fasta_lengths_from_fai(hap_path(hap, "fai")).items()
            if c.startswith("chr")}
    centr = load_bed3(hap_path(hap, "centr")).groupby("chr")
    fams = load_censat_families(hap)
    abp = load_array_bp(hap)
    fbp = load_flag_bp(hap)
    dev = load_dev_track(hap)
    chr_list = [f"chr{i}" for i in range(1, 23)] + [HAP_SEX[hap]]
    concord_wg = (100.0 * (1 - sum(fbp.values()) / sum(abp.values()))
                  if abp else float("nan"))

    inner = cell.subgridspec(6, 4, hspace=0.60, wspace=0.16)
    bbox = cell.get_position(fig)
    fig.text(0.012, bbox.y1 + 0.020, letter, ha="left", va="bottom",
             fontsize=FS_PANEL, fontweight="bold", color="black")
    fig.text(0.055, bbox.y1 + 0.020,
             f"{HAP_PARENT[hap]} Haplotype  "
             f"({concord_wg:.2f}% satellite-array concordant)",
             ha="left", va="bottom", fontsize=FS_AXIS, fontweight="bold",
             color="black")
    fig.text(0.014, (bbox.y0 + bbox.y1) / 2, "% deviated reads\n(per window)",
             ha="center", va="center", rotation=90, fontsize=FS_AXIS - 1,
             color="black")

    bottom_idx = {}
    for idx in range(len(chr_list)):
        bottom_idx[idx % 4] = idx

    for idx, chrname in enumerate(chr_list):
        r, c = idx // 4, idx % 4
        L = clen.get(chrname, 0)
        if L == 0:
            continue
        cc_cell = inner[r, c].subgridspec(2, 1, height_ratios=[0.16, 1.0], hspace=0.06)
        ax_fam = fig.add_subplot(cc_cell[0])
        ax_trk = fig.add_subplot(cc_cell[1])
        crows = []
        if chrname in centr.groups:
            crows = [(int(x["start"]), int(x["end"]))
                     for _, x in centr.get_group(chrname).iterrows()]
        arr_mb = abp.get(chrname, 0) / 1e6
        fl_mb = fbp.get(chrname, 0) / 1e6
        cc = 100.0 * (1 - fbp.get(chrname, 0) / abp[chrname]) if abp.get(chrname) else float("nan")
        draw_cell(ax_fam, ax_trk, chrname, L, fams.get(chrname, []), crows,
                  dev.get(chrname, []), cc, arr_mb - fl_mb, arr_mb, HAPCOL[hap],
                  show_x=(idx == bottom_idx[c]))

    for idx in range(len(chr_list), 24):
        ax = fig.add_subplot(inner[idx // 4, idx % 4]); ax.axis("off")
    return concord_wg


def main():
    LOG_DIR.mkdir(exist_ok=True)
    fig = plt.figure(figsize=(COL["double"], 9.3))
    outer = fig.add_gridspec(2, 1, left=0.055, right=0.985, top=0.955,
                             bottom=0.075, hspace=0.22)
    cwg1 = draw_block(fig, outer[0], 1, "A")     # top = Paternal
    cwg2 = draw_block(fig, outer[1], 2, "B")     # bottom = Maternal

    fig.text(0.52, 0.050, "Assembly position (Mb)", ha="center", va="top",
             fontsize=FS_AXIS, color="black")
    fam_handles = [mpatches.Patch(fc=FAM_COL[f], label=FAM_LABEL[f]) for f in FAM_ORDER]
    fam_handles += [mpatches.Patch(fc=CEN_COL, alpha=0.55, label="Centromere"),
                    mpatches.Patch(fc=DEV_COL, label="% deviated reads")]
    leg = fig.legend(
        handles=fam_handles, loc="lower center", ncol=7,
        bbox_to_anchor=(0.5, 0.004), fontsize=FS_LEG,
        frameon=True, framealpha=1.0, edgecolor="black",
        handlelength=1.2, handletextpad=0.4, columnspacing=1.2)
    leg.get_frame().set_linewidth(0.6)

    save_fig(fig, str(HERE / "FigureS11_VerityMap"))
    plt.close(fig)
    (LOG_DIR / "FigureS11_veritymap.log").write_text(
        f"Hap1 concordant_wg={cwg1:.2f}%\nHap2 concordant_wg={cwg2:.2f}%\n")
    print(f"Saved FigureS11_VerityMap  Hap1={cwg1:.2f}%  Hap2={cwg2:.2f}%")


if __name__ == "__main__":
    main()
