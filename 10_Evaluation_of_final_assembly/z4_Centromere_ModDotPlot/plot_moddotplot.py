#!/usr/bin/env python3
"""
Figure 12 — centromere ModDotPlot grid, KOREF1 vs CHM13.

One figure: A (top) = Paternal haplotype grid, B (bottom) = Maternal grid.
Each panel = ModDotPlot identity comparison of one centromere window
(X-axis = KOREF1, Y-axis = CHM13), with the satellite (cenSat) annotation as a
top track (KOREF1) and a right track (CHM13). Per-panel annotation reports the
active α-satellite HOR (α-HOR) array size and the KOREF1–CHM13 identity computed
*within the α-HOR array only* (whole-window identity is uninformative).

Data: Manuscript/.../CHM13_Comparison/figures/moddotplot_grid_data
      (ModDotPlot COMPARE .bedpe + unified_censat.bed per hap/chrom).
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.colors import BoundaryNorm

sys.path.insert(0, "/path/to/KOREF/Manuscripts/Figures/_style")
from grnar_style import apply_style, save_fig, COL  # noqa: E402
apply_style()

HERE = Path(__file__).resolve().parent
CACHE = HERE / "_data" / "moddotplot"
SRC = Path("/path/to/KOREF/Manuscript/Section2_GenomeCharacterization/"
           "CHM13_Comparison/figures/moddotplot_grid_data")
HAP_CHROMS = {"hap1": [f"chr{i}" for i in range(1, 23)] + ["chrY"],
              "hap2": [f"chr{i}" for i in range(1, 23)] + ["chrX"]}
HAPLAB = {"hap1": "Paternal Haplotype", "hap2": "Maternal Haplotype"}
PREP_LOG = SRC.parent.parent / "logs" / "08_moddotplot_grid_prep.log"


def load_region_table(p):
    """(hap,chrom) -> (chm13_start, chm13_end, koref_start, koref_end) absolute bp."""
    regions, seen = {}, False
    for line in open(p):
        line = line.rstrip("\n")
        if not seen:
            if line.startswith("hap\tchr\tCHM13_region"):
                seen = True
            continue
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        hap, chrom, creg, kreg = parts[:4]
        try:
            cs, ce = (int(x) for x in creg.split("-"))
            ks, ke = (int(x) for x in kreg.split("-"))
        except ValueError:
            continue
        regions[(hap, chrom)] = (cs, ce, ks, ke)
    return regions


REGIONS = load_region_table(PREP_LOG)
WIN = 30000          # ModDotPlot window (bp)
N = 1000             # 30 Mb / 30 kb bins
NCOLS = 6

# ModDotPlot Spectral_11 identity colour scale (86–100%)
SPECTRAL_BOUNDS = np.linspace(86, 100, 12)
SPECTRAL_CMAP = plt.get_cmap("Spectral_r", 11).copy()
SPECTRAL_CMAP.set_bad("white")
SPECTRAL_NORM = BoundaryNorm(SPECTRAL_BOUNDS, ncolors=11)

CAT_ORDER = ["hor", "dhor", "mon", "hsat1A", "hsat1B", "hsat2", "hsat3",
             "bsat", "gsat", "rDNA", "ct", "censat"]
CAT_DISPLAY = {"hor": "α-HOR", "dhor": "dHOR", "mon": "α-mon",
               "hsat1A": "HSat1A", "hsat1B": "HSat1B", "hsat2": "HSat2",
               "hsat3": "HSat3", "bsat": "βSat", "gsat": "γSat",
               "rDNA": "rDNA", "ct": "ct", "censat": "cenSat"}
CAT_COLOR = {"hor": "#FF6600", "dhor": "#FF9200", "mon": "#FFCC99",
             "hsat1A": "#00DE60", "hsat1B": "#1B998B", "hsat2": "#0080FA",
             "hsat3": "#335189", "bsat": "#FA99FF", "gsat": "#AC33C7",
             "rDNA": "#333333", "ct": "#E0E0E0", "censat": "#00CCCC"}


def _bedpe_paths(hap, chrom):
    d = SRC / hap / chrom
    sx, sy = f"CHM13_{chrom}_centro", f"KOREF1_{hap}_{chrom}_centro"
    return (d / "moddotplot" / f"{sx}_{sy}" / f"{sx}_{sy}_COMPARE.bedpe",
            d / "unified_censat.bed", sx, sy)


def load_track(bed, seq):
    """[(start, end, class)] for a sequence from unified_censat.bed (window coords)."""
    out = []
    for line in open(bed):
        p = line.rstrip("\n").split("\t")
        if len(p) < 4 or p[0] != seq:
            continue
        out.append((int(p[1]), int(p[2]), p[3]))
    return out


def _mask_from_intervals(intervals):
    m = np.zeros(N, bool)
    for s, e in intervals:
        m[max(0, s // WIN):min(N, (e - 1) // WIN + 1)] = True
    return m


def panel_data(hap, chrom):
    """Cached: (mat [chm13×koref], hor_size_Mb, identity_pct, kor_track, chm_track)."""
    bedpe, bed, sx, sy = _bedpe_paths(hap, chrom)
    kor_track = load_track(bed, sy) if bed.exists() else []
    chm_track = load_track(bed, sx) if bed.exists() else []
    cf = CACHE / f"{hap}_{chrom}.npz"
    if cf.exists():
        z = np.load(cf)
        return z["mat"], float(z["hor"]), float(z["ident"]), kor_track, chm_track
    if not bedpe.exists():
        return None, np.nan, np.nan, kor_track, chm_track
    mat = np.full((N, N), np.nan, np.float32)        # [chm13_bin, koref_bin]
    for line in open(bedpe):
        if line.startswith(("#", "query")):
            continue
        p = line.split("\t")
        ci = (int(p[1]) - 1) // WIN                  # CHM13 (query)
        ki = (int(p[4]) - 1) // WIN                  # KOREF1 (reference)
        if 0 <= ci < N and 0 <= ki < N:
            mat[ci, ki] = float(p[6])
    kor_hor = [(s, e) for s, e, c in kor_track if c == "hor"]
    chm_hor = [(s, e) for s, e, c in chm_track if c == "hor"]
    hor_size = sum(e - s for s, e in kor_hor) / 1e6
    ident = np.nan
    if kor_hor and chm_hor:
        km, cm = _mask_from_intervals(kor_hor), _mask_from_intervals(chm_hor)
        sub = mat[np.ix_(cm, km)]                    # (chm αHOR, kor αHOR)
        if sub.size and np.isfinite(sub).any():
            col_max = np.nanmax(np.where(np.isfinite(sub), sub, np.nan), axis=0)
            ident = float(np.nanmean(col_max))
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(cf, mat=mat, hor=hor_size, ident=ident)
    return mat, hor_size, ident, kor_track, chm_track


def draw_cell(parent, hap, chrom, fig):
    mat, hor, ident, kor_tr, chm_tr = panel_data(hap, chrom)
    inner = GridSpecFromSubplotSpec(2, 2, width_ratios=[1.0, 0.07],
                                    height_ratios=[0.07, 1.0], wspace=0.04,
                                    hspace=0.04, subplot_spec=parent)
    ax_top = fig.add_subplot(inner[0, 0])
    ax_main = fig.add_subplot(inner[1, 0])
    ax_right = fig.add_subplot(inner[1, 1])
    edges = np.arange(N + 1) * WIN / 1e6             # Mb
    if mat is not None:
        ax_main.pcolormesh(edges, edges, mat, cmap=SPECTRAL_CMAP,
                           norm=SPECTRAL_NORM, shading="flat", rasterized=True)
    ax_main.set_xlim(0, edges[-1]); ax_main.set_ylim(0, edges[-1])
    # Mb coordinate ticks at both ends (X = KOREF1, Y = CHM13)
    ax_main.set_xticks([0, edges[-1]]); ax_main.set_yticks([0, edges[-1]])
    reg = REGIONS.get((hap, chrom))
    if reg:
        cs, ce, ks, ke = reg
        ax_main.set_xticklabels([f"{ks/1e6:.0f}", f"{ke/1e6:.0f}"])
        ax_main.set_yticklabels([f"{cs/1e6:.0f}", f"{ce/1e6:.0f}"])
    else:
        ax_main.set_xticklabels([]); ax_main.set_yticklabels([])
    ax_main.tick_params(length=1.3, pad=1, labelsize=4.2, colors="#333333")
    for sp in ax_main.spines.values():
        sp.set_linewidth(0.4); sp.set_color("#333333")

    for ax, track, horiz in ((ax_top, kor_tr, True), (ax_right, chm_tr, False)):
        for s, e, c in track:
            col = CAT_COLOR.get(c, "#E0E0E0")
            xy = (s / 1e6, 0) if horiz else (0, s / 1e6)
            w, h = ((e - s) / 1e6, 1) if horiz else (1, (e - s) / 1e6)
            ax.add_patch(mpatches.Rectangle(xy, w, h, fc=col, ec="none", zorder=2))
        if horiz:
            ax.set_xlim(0, edges[-1]); ax.set_ylim(0, 1)
        else:
            ax.set_ylim(0, edges[-1]); ax.set_xlim(0, 1)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.add_patch(mpatches.Rectangle((0, 0), *( (edges[-1], 1) if horiz else (1, edges[-1]) ),
                     fill=False, ec="#888888", lw=0.3, clip_on=False, zorder=3))

    ax_top.text(0.5, 1.45, chrom.replace("chr", "chr "), transform=ax_top.transAxes,
                fontsize=6.5, fontweight="bold", ha="center", va="bottom", color="#222")


def draw_grid(fig, hap, top, bottom):
    chroms = HAP_CHROMS[hap]
    nrows = int(np.ceil(len(chroms) / NCOLS))
    gs = fig.add_gridspec(nrows, NCOLS, left=0.045, right=0.985, top=top,
                          bottom=bottom, wspace=0.22, hspace=0.45)
    for k, c in enumerate(chroms):
        draw_cell(gs[k // NCOLS, k % NCOLS], hap, c, fig)
    return gs, nrows


# ── figure: A (Paternal) over B (Maternal) ─────────────────────────
fig = plt.figure(figsize=(COL["double"], 9.7))
hdr, gap = 0.033, 0.045
top, bot = 0.965, 0.055
usable = (top - bot) - 2 * hdr - gap
hA = hB = usable / 2
yA_hdr = top
draw_grid(fig, "hap1", top - hdr, top - hdr - hA)
yB_hdr = top - hdr - hA - gap
draw_grid(fig, "hap2", yB_hdr - hdr, yB_hdr - hdr - hB)

x_mid = (0.045 + 0.985) / 2
fig.text(0.012, yA_hdr, "A", fontsize=11, fontweight="bold", va="top")
fig.text(x_mid, yA_hdr, HAPLAB["hap1"], fontsize=8.5, fontweight="bold", va="top", ha="center")
fig.text(0.012, yB_hdr, "B", fontsize=11, fontweight="bold", va="top")
fig.text(x_mid, yB_hdr, HAPLAB["hap2"], fontsize=8.5, fontweight="bold", va="top", ha="center")

# satellite legend (bottom strip)
handles = [mpatches.Patch(fc=CAT_COLOR[c], ec="none", label=CAT_DISPLAY[c]) for c in CAT_ORDER]
leg = fig.legend(handles=handles, loc="lower center", ncol=12, frameon=True,
                 fontsize=5.6, bbox_to_anchor=(0.5, 0.004), handlelength=1.0,
                 handletextpad=0.4, columnspacing=0.9, borderpad=0.6)
leg.get_frame().set_linewidth(0.5)
leg.get_frame().set_edgecolor("#333333")
leg.get_frame().set_facecolor("white")

save_fig(fig, str(HERE / "FigureS6_ModDotPlot_centromere"))
print("Saved → FigureS6_ModDotPlot_centromere.{pdf,svg,tiff,png}")
