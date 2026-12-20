#%%
"""
Figure 8.
Panel C: QV at k = 31 and k = 21 as paired bars on one axis; KOREF1 = hybrid (union-sum, each > 1) from raw reads (analysis 28),
comparators as published (Supplementary Table 2). Panel D: Flagger on SecPhase-corrected alignments (analysis 02). Panel E: regenerated hap-mers (analysis 24). Others unchanged.

Top row (A-C): assembly statistics vs published T2T human genomes (zoomed x).
  A Genome Size · B NG50 · C Genome-wide consensus quality (QV)
Middle row (D-E):
  D Flagger reliability (winnowmap) — donut (Correctly Haploid %) + region error
    bar, HiFi stacked over ONT. Stacking gives each bar the full half-width.
  E Trio hap-mer blob: chromosomes by parent-specific k-mer content, full range
    so chrY is on scale, autosomes and chrX in an inset. Both share one marker
    size scale (chromosome length); purity numbers sit in the lower-right key.
Bottom row (F-H): integrity panels — F satellite copy number, G mean regional AQI,
  H structural-error-free elements (drawn by plot_integrity_combined).

NucFlag moved to Supplementary. Size/NG50 from _data cache; hap-mer counts from
Supplementary/_data (same source as Figure 17).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import ConnectionPatch
from matplotlib.legend_handler import HandlerBase

# figure_utils (Flagger loaders + paths). Imported BEFORE apply_style so its
# Nature rcParams are overridden by GR/NAR below.
sys.path.append("/path/to/KOREF/Manuscript")
import figure_utils as fu   # noqa: E402

_STYLE_DIR = Path("/path/to/KOREF/Manuscripts/Figures/_style")  # absolute: file-relative parents[] broke when this dir moved (2026-10-20)
sys.path.insert(0, str(_STYLE_DIR))
from grnar_style import apply_style, save_fig, COL   # noqa: E402
apply_style()

# integrity panels (satellite copy number + functional-element accuracy) drawn
# as the bottom row; module-level import only loads its data, not a figure.
_AI_DIR = Path("/path/to/KOREF/Manuscripts/Figures/assembly_integrity")  # absolute: file-relative parents[] broke when this dir moved (2026-10-20)
sys.path.insert(0, str(_AI_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent)); from integrity_panels import draw as draw_integrity   # noqa: E402  (G, H with CpG and repeat classes)

MAIN = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/manuscript/publication/Figures/Main")
FS_PANEL = 8; FS_TITLE = 7; FS_LABEL = 7; FS_TICK = 6; FS_ANNOT = 5.5; FS_LEGEND = 6

# ══════════════════════════════════════════════════════════════════════
# PANEL A-C data
# ══════════════════════════════════════════════════════════════════════
ASM_NAMES = ["KOREF1 (Pat)", "KOREF1 (Mat)",
             "CN1 (Pat)", "CN1 (Mat)", "T2T-YAO (Pat)", "T2T-YAO (Mat)",
             "I002C (Pat)", "I002C (Mat)", "HG002 (Pat)", "HG002 (Mat)",
             "CHM13"]
QV31 = {"KOREF1 (Pat)": 67.45, "KOREF1 (Mat)": 67.89, "T2T-YAO (Pat)": 69.04, "T2T-YAO (Mat)": 67.24,
        "HG002 (Pat)": 69.30, "HG002 (Mat)": 68.50}
QV21 = {"KOREF1 (Pat)": 71.05, "KOREF1 (Mat)": 70.14, "CN1 (Pat)": 59.37, "CN1 (Mat)": 60.11,
        "T2T-YAO (Pat)": 78.23, "T2T-YAO (Mat)": 74.84, "I002C (Pat)": 83.08, "I002C (Mat)": 82.05,
        "HG002 (Pat)": 76.31, "HG002 (Mat)": 76.11, "CHM13": 73.94}
K_NOT_STATED = {"CN1 (Pat)", "CN1 (Mat)"}
COLOR_ASM = {"KOREF1 (Pat)": "#CD313A", "KOREF1 (Mat)": "#0047A0"}
GREY = "#AAAAAA"
_cache = pd.read_csv(MAIN / "_data" / "assembly_sizes.tsv",
                     sep="\t").set_index("assembly")
dict_totlen = {n: int(_cache.loc[n, "total_length"]) for n in ASM_NAMES}
dict_ng50 = {n: int(_cache.loc[n, "ng50"]) for n in ASM_NAMES}
asm_colors = [COLOR_ASM.get(n, GREY) for n in ASM_NAMES]


def barh_panel(ax, names, values, colors, title, xlabel,
               xlim, xticks, fmt_tick, fmt_annot=None, show_yticks=True):
    if fmt_annot is None:
        fmt_annot = fmt_tick
    ax.barh(names[::-1], values[::-1], color=colors[::-1], zorder=3, height=0.7)
    ax.set_xlabel(xlabel, fontsize=FS_LABEL)
    ax.set_title(title, fontweight="bold", fontsize=FS_TITLE, va="center", y=1.02)
    ax.set_xticks(xticks)
    ax.set_xticklabels([fmt_tick(v) for v in xticks], fontsize=FS_TICK)
    ax.set_xlim(xlim)
    ax.set_ylim(-0.5, len(names) - 0.5)
    ax.grid(axis="x", color="#EEEEEE", lw=0.5, ls="--", zorder=1)
    ax.axhline(len(names) - 2.5, lw=0.8, ls="--", color="#888888")
    if show_yticks:
        ax.tick_params(axis="y", labelsize=FS_TICK)
    else:
        ax.set_yticks([])
    gap = (xlim[1] - xlim[0]) * 0.01
    for i, v in enumerate(values[::-1]):
        ax.text(v + gap, i, fmt_annot(v), va="center", ha="left", fontsize=FS_ANNOT)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.6); sp.set_zorder(10)


def add_panel_label(fig, ax, label, dx=-0.0175, dy=0.012):
    pos = ax.get_position()
    fig.text(pos.x0 + dx, pos.y1 + dy, label, fontsize=FS_PANEL,
             fontweight="bold", va="bottom", ha="left", transform=fig.transFigure)


# ══════════════════════════════════════════════════════════════════════
# PANEL D (Flagger donut + region bar) — replicated from Figure2 a/b
# ══════════════════════════════════════════════════════════════════════
_HAP_COLOR = "#1565C0"; _ERR_COLOR_M = "#C07878"
_DUP_COLOR_M = "#C0A870"; _COL_COLOR_M = "#9080B0"


class _NoHandle(HandlerBase):
    def create_artists(self, legend, orig_handle, xdescent, ydescent,
                       width, height, fontsize, trans):
        return [mpatches.Rectangle((0, 0), 0, 0, visible=False, transform=trans)]


def draw_donut(ax, hap, err, dup, col, platform):
    ax.pie([hap, err, dup, col],
           colors=[_HAP_COLOR, _ERR_COLOR_M, _DUP_COLOR_M, _COL_COLOR_M],
           startangle=(hap / 100.0) * 360.0, counterclock=False,
           wedgeprops=dict(width=0.27, edgecolor="white", linewidth=0.6))
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1)
    ax.text(0, 0.14, f"{hap:.1f}%", ha="center", va="center",
            fontsize=FS_TITLE + 5, fontweight="bold", color=_HAP_COLOR)
    ax.text(0, -0.26, "Correctly\nHaploid", ha="center", va="center",
            fontsize=FS_ANNOT + 1, fontweight="bold", linespacing=1.3, color="black")
    ax.set_title(platform, fontsize=FS_TITLE + 3, fontweight="bold", pad=3)


def draw_region_bar(ax, rd_tuple, title="", legend=False):
    rd, region_totals = rd_tuple
    x = np.arange(len(fu.REGION_CATS)); width = 0.60
    bot = np.zeros(len(fu.REGION_CATS))
    for label, color in [("Err", _ERR_COLOR_M), ("Dup", _DUP_COLOR_M),
                         ("Col", _COL_COLOR_M)]:
        vals = np.array([rd[label].get(c, 0) / 1e6 for c in fu.REGION_CATS])
        ax.bar(x, vals, width, bottom=bot, color=color, zorder=3,
               edgecolor="#BBBBBB", linewidth=0.3)
        bot += vals
    wg_bp = max(sum(region_totals.values()), 1)
    for xi, total_mbp in enumerate(bot):
        pct = 100.0 * (total_mbp * 1e6) / wg_bp
        ax.text(xi, total_mbp + 1.2, f"{total_mbp:.2f}M\n({pct:.3f}%)",
                va="bottom", ha="center", fontsize=FS_ANNOT - 0.5, linespacing=1.2)
    ax.set_ylim(0, 38); ax.set_yticks([0, 10, 20, 30])
    ax.set_box_aspect(0.66); ax.set_anchor("N")
    ax.set_xticks(x)
    ax.set_xticklabels(fu.REGION_LABELS, fontsize=FS_TICK, ha="center",
                       multialignment="center")
    ax.set_ylabel("Error (Mbp)", fontsize=FS_LABEL)
    ax.set_zorder(3)
    ax.grid(axis="y", color="#E8E8E8", lw=0.4, ls="--", zorder=1)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_color("black"); sp.set_linewidth(0.6)
    ax.tick_params(axis="x", labelsize=FS_TICK, length=0)
    ax.tick_params(axis="y", labelsize=FS_TICK)
    if legend:  # Err/Dup/Col key in the empty upper area of the bar plot
        hs = [mpatches.Patch(fc=_ERR_COLOR_M, ec="#BBBBBB", lw=0.4, label="Erroneous"),
              mpatches.Patch(fc=_DUP_COLOR_M, ec="#BBBBBB", lw=0.4, label="Duplicated"),
              mpatches.Patch(fc=_COL_COLOR_M, ec="#BBBBBB", lw=0.4, label="Collapsed")]
        ax.legend(handles=hs, loc="upper right", ncol=1, fontsize=FS_LEGEND - 1.5,
                  frameon=True, edgecolor="#BBBBBB", framealpha=0.95, fancybox=False,
                  handlelength=0.8, handleheight=0.8, handletextpad=0.3,
                  labelspacing=0.22, borderpad=0.3, borderaxespad=0.3)
    if title:
        ax.set_title(title, fontsize=FS_ANNOT, fontweight="bold", pad=4, linespacing=1.4)


# Flagger data (winnowmap)
# SecPhase run (analysis 02); error by region from 04_flagger_by_region.py (each base counted once)
P1 = Path(__file__).resolve().parents[3]
FLAG = P1 / "analyses/02_Flagger_Secphase_Evaluation/flagger"
SUMMARY = {"HiFi": FLAG / "HiFi_1kb_QV20/prediction_summary_final.tsv", "ONT": FLAG / "ONT_10kb_QV15/prediction_summary_final.tsv"}
_REG = pd.read_csv(P1 / "analyses/33_Fig2C_QV_Comparator/results/tables/flagger_error_by_region.run02.tsv", sep="\t")


def _wg_pct(path):
    df = fu.load_flagger_summary(path)
    r = df[df["Category_Name"] == "WHOLE_GENOME"].iloc[0]
    return float(r["Hap"]), float(r["Err"]), float(r["Dup"]), float(r["Col"])


hap_pct = {p: _wg_pct(SUMMARY[p]) for p in ("HiFi", "ONT")}
_chr_len = {h: fu.fasta_lengths_from_fai(fu.hap_path(h, "fai")) for h in (1, 2)}


def _region_data(platform):
    d = _REG[_REG.platform == platform].set_index(["label", "region"])["bp"]
    res = {lbl: {c: int(d[lbl, c]) for c in fu.REGION_CATS} for lbl in ("Err", "Dup", "Col")}
    return res, {"genome": sum(_chr_len[1][c] for c in _chr_len[1]) + sum(_chr_len[2][c] for c in _chr_len[2])}


region_data = {p: _region_data(p) for p in ("HiFi", "ONT")}


def _bar_title(platform):
    _h, e, d, c = hap_pct[platform]
    rd, _ = region_data[platform]
    mbp = sum(rd[l].get(cat, 0) for l in ("Err", "Dup", "Col")
              for cat in fu.REGION_CATS) / 1e6
    return f"Total Error: {e+d+c:.2f}%\n({mbp:.0f} Mb)"


# ══════════════════════════════════════════════════════════════════════
# PANEL E data — trio hap-mer blob (Merqury parent-specific k-mers)
# ══════════════════════════════════════════════════════════════════════
import csv                                                    # noqa: E402
from collections import defaultdict                           # noqa: E402

_COUNT = (MAIN.parent
          / "Supplementary" / "_data" / "KOREF1_hapmers.relabeled.count")
BLOB = defaultdict(list)          # hap -> [(chrom, maternal, paternal, bp)]
H1, H2 = "hap1 (paternal)", "hap2 (maternal)"
_BP = {(_r[0], _r[1]): float(_r[4]) for _r in list(csv.reader(open(_COUNT), delimiter="\t"))[1:]}      # lengths only
# regenerated hap-mers, k = 21 (analysis 24)
for _r in csv.DictReader(open(P1 / "analyses/24_Hapmer_Regeneration/results/tables/trio_eval.per_chromosome.tsv"), delimiter="\t"):
    if _r["run"] == "NEW_k21_primary_par3":
        _h = {"hap1": H1, "hap2": H2}[_r["hap"]]
        BLOB[_h].append((_r["contig"], float(_r["maternal_hapmers"]), float(_r["paternal_hapmers"]), _BP[_h, _r["contig"]]))
assert len(BLOB[H1]) == len(BLOB[H2]) == 23
_BCOL = {H1: COLOR_ASM["KOREF1 (Pat)"], H2: COLOR_ASM["KOREF1 (Mat)"]}
_bsz = [x[3] for v in BLOB.values() for x in v]
_smin, _smax = min(_bsz), max(_bsz)
_SPT = 70.0                       # one marker-size scale for axes and inset
BLOB_FULL = max(max(x[1], x[2]) for v in BLOB.values() for x in v) * 1.02 / 1e6
BLOB_ZOOM = max(max(x[1], x[2]) for v in BLOB.values() for x in v
                if x[0] != "chrY") * 1.12 / 1e6


def _blob_scatter(ax, drop_chrY=False):
    for hap in (H1, H2):
        pts = [x for x in BLOB[hap] if not (drop_chrY and x[0] == "chrY")]
        ax.scatter([x[1] / 1e6 for x in pts], [x[2] / 1e6 for x in pts],
                   s=[4 + (x[3] - _smin) / (_smax - _smin) * _SPT for x in pts],
                   facecolor=_BCOL[hap], edgecolor="black", linewidths=0.25,
                   alpha=0.6, zorder=3)


def blob_stats():
    """Off-parent fraction per haplotype, the purity floor, and chrY."""
    out = {}
    for hap in (H1, H2):
        own_i, oth_i = (2, 1) if hap == H1 else (1, 2)
        own = sum(x[own_i] for x in BLOB[hap])
        oth = sum(x[oth_i] for x in BLOB[hap])
        per = [100.0 * x[own_i] / (x[own_i] + x[oth_i]) for x in BLOB[hap]]
        out[hap] = (100.0 * oth / (own + oth), min(per))
    y = next(x for x in BLOB[H1] if x[0] == "chrY")
    out["chrY"] = 100.0 * y[2] / (y[2] + y[1])
    return out


def draw_blob(ax):
    """Full-range blob so chrY is on scale, with the autosomes in an inset."""
    from matplotlib.patches import Rectangle
    _blob_scatter(ax)
    pad = 0.05 * BLOB_FULL
    ax.set_xlim(-pad, BLOB_FULL + pad); ax.set_ylim(-pad, BLOB_FULL + pad)
    ax.set_box_aspect(1); ax.set_anchor("N")
    ax.set_xticks([0, 5, 10, 15]); ax.set_yticks([0, 5, 10, 15])
    ax.tick_params(labelsize=FS_TICK, pad=1.5)
    ax.grid(True, color="#EEEEEE", lw=0.45, ls="--", zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel("Maternal hap-mers (millions)", fontsize=FS_LABEL - 1, labelpad=2)
    ax.set_ylabel("Paternal hap-mers (millions)", fontsize=FS_LABEL - 1, labelpad=2)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.6)

    # chrY labelled at the point, no leader line
    chrY = next(x for x in BLOB[H1] if x[0] == "chrY")
    ax.text(chrY[1] / 1e6 + 0.55, chrY[2] / 1e6, "chrY", fontsize=FS_ANNOT,
            va="center", ha="left", color="0.25")

    axi = ax.inset_axes([0.40, 0.42, 0.575, 0.555])
    _blob_scatter(axi, drop_chrY=True)
    ipad = 0.07 * BLOB_ZOOM
    axi.set_xlim(-ipad, BLOB_ZOOM + ipad); axi.set_ylim(-ipad, BLOB_ZOOM + ipad)
    axi.set_xticks([0, 0.5, 1.0, 1.5]); axi.set_yticks([0, 0.5, 1.0, 1.5])
    axi.tick_params(labelsize=FS_TICK - 1.5, pad=1.0, length=1.8)
    axi.grid(True, color="#F0F0F0", lw=0.4, ls="--", zorder=0)
    axi.set_axisbelow(True); axi.set_facecolor("white")
    for sp in axi.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.5); sp.set_color("0.45")

    # zoom region marked by the box alone; widened past the marker radii so it
    # encloses the blobs rather than cutting them
    rp = 0.34 * BLOB_ZOOM
    ax.add_patch(Rectangle((-rp, -rp), BLOB_ZOOM + 2 * rp, BLOB_ZOOM + 2 * rp,
                           fill=False, edgecolor="0.55", linewidth=0.5, zorder=4))
    return axi


def draw_blob_sizekey(ax):
    """Chromosome-length size key, inside the inset where circles resolve."""
    from matplotlib.lines import Line2D
    mm = lambda bp: (4 + (bp - _smin) / (_smax - _smin) * _SPT) ** 0.5
    handles = [Line2D([0], [0], marker="o", linestyle="", markerfacecolor="0.72",
                      markeredgecolor="black", markeredgewidth=0.3,
                      markersize=mm(v * 1e6), label=f"{v}")
               for v in (50, 150, 250)]
    leg = ax.legend(handles=handles, title="Chromosome length (Mb)",
                    loc="upper right", frameon=True, edgecolor="#BBBBBB",
                    framealpha=1.0, fancybox=False, fontsize=FS_LEGEND - 1.5,
                    title_fontsize=FS_LEGEND - 1.5, handletextpad=0.6,
                    labelspacing=0.55, borderpad=0.45, borderaxespad=0.5,
                    handleheight=1.5)
    leg.get_frame().set_linewidth(0.5)
    leg.set_zorder(6)


def draw_blob_legend(ax):
    """Purity numbers as a framed key in the empty lower-right quadrant."""
    from matplotlib.lines import Line2D
    st = blob_stats()
    dot = lambda c: Line2D([0], [0], marker="o", linestyle="", markersize=3.4,
                           markerfacecolor=c, markeredgecolor="black",
                           markeredgewidth=0.3)
    blank = Line2D([0], [0], linestyle="", marker="")
    leg = ax.legend([dot(_BCOL[H1]), dot(_BCOL[H2]), blank, blank],
                    [f"Paternal  {st[H1][0]:.2f}% off-parent",
                     f"Maternal  {st[H2][0]:.2f}% off-parent",
                     f"Lowest chromosome  {min(st[H1][1], st[H2][1]):.1f}%",
                     f"chrY  {st['chrY']:.3f}%"],
                    loc="lower right", frameon=True, edgecolor="#BBBBBB",
                    framealpha=1.0, fancybox=False, fontsize=FS_LEGEND - 1,
                    handletextpad=0.5, labelspacing=0.42, borderpad=0.55,
                    borderaxespad=0.6)
    leg.get_frame().set_linewidth(0.6)
    leg.set_zorder(6)


# ══════════════════════════════════════════════════════════════════════
# BUILD FIGURE
# ══════════════════════════════════════════════════════════════════════
FIG_H = 9.05                      # GR/NAR cap is 9.06 in
fig = plt.figure(figsize=(COL["double"], FIG_H))
outer = GridSpec(3, 1, figure=fig, height_ratios=[2.70, 2.88, 3.30], hspace=0.26,
                 left=0.075, right=0.965, top=0.975, bottom=0.075)

# ── Top: A / B / C ──
gtop = outer[0].subgridspec(1, 3, wspace=0.06, width_ratios=[1, 1, 1.62])
ax_size = fig.add_subplot(gtop[0, 0])
ax_ng50 = fig.add_subplot(gtop[0, 1])
gqv = gtop[0, 2].subgridspec(1, 2, wspace=0.02, width_ratios=[1, 0.25])
ax_qv = fig.add_subplot(gqv[0, 0]); ax_reads = fig.add_subplot(gqv[0, 1])
barh_panel(ax_size, ASM_NAMES, [dict_totlen[n] for n in ASM_NAMES], asm_colors,
           "Genome Size", "Size (bp)", (2e9, 3.35e9), [2e9, 2.4e9, 2.8e9, 3.2e9],
           lambda v: f"{v/1e9:g}G", lambda v: f"{v/1e9:.2f}G", show_yticks=True)
barh_panel(ax_ng50, ASM_NAMES, [dict_ng50[n] for n in ASM_NAMES], asm_colors,
           "NG50", "Size (bp)", (100e6, 172e6), [100e6, 120e6, 140e6, 160e6],
           lambda v: f"{v/1e6:g}M", lambda v: f"{v/1e6:.2f}M", show_yticks=False)
# C: one axis, paired bars (k = 31 solid, k = 21 light); an assembly with one published value has one bar
barh_panel(ax_qv, ASM_NAMES, [0] * len(ASM_NAMES), asm_colors, "Genome-wide Consensus Quality (QV)", "QV", (50, 88),
           [50, 60, 70, 80], lambda v: f"{v:.0f}", lambda v: "", show_yticks=False)
PER_ERR = {n: f" (1 error per {10 ** (QV31[n] / 10) / 1e6:.1f} Mb)" for n in COLOR_ASM}
SOLID = {"KOREF1 (Pat)": "#CD313A", "KOREF1 (Mat)": "#0047A0"}; LIGHT = {"KOREF1 (Pat)": "#EDA9AD", "KOREF1 (Mat)": "#9DB9DC"}
for i, n in enumerate(ASM_NAMES[::-1]):
    bars = [(QV31[n], SOLID.get(n, "#858585"), "white", "k = 31")] if n in QV31 else []
    bars.append((QV21[n], LIGHT.get(n, "#CFCFCF"), "#222222", "" if n in K_NOT_STATED else "k = 21"))
    for (v, c, tc, lab), y in zip(bars, (i + 0.205, i - 0.205) if len(bars) == 2 else (i,)):
        ax_qv.barh(y, v - 50, left=50, height=0.39, color=c, zorder=3)
        ax_qv.text(50.5, y - 0.02, lab, va="center", ha="left", fontsize=4.6, color=tc, zorder=4)
        ax_qv.text(v + 0.4, y - 0.02, f"{v:.2f}" + ("*" if n in K_NOT_STATED else "") + (PER_ERR.get(n, "") if lab == "k = 31" else ""),
                   va="center", ha="left", fontsize=5, zorder=4, fontweight="bold" if n in PER_ERR and lab == "k = 31" else "normal")

# reads behind each hybrid k-mer database (Supplementary Table 2b), one label per assembly
READS = [("KOREF1", "Illumina"), ("CN1", "Illumina"), ("T2T-YAO", "Element"), ("I002C", "MGI"), ("HG002", "Element"), ("CHM13", "Illumina")]
ax_reads.set_axis_off(); ax_reads.set_xlim(0, 1); ax_reads.set_ylim(-0.5, len(ASM_NAMES) - 0.5)
ax_reads.set_title("Hybrid\nk-mers", fontsize=FS_ANNOT, fontweight="bold", loc="left", x=0.1, pad=3, linespacing=1.05)
for a, short in READS:
    ys = [i for i, n in enumerate(ASM_NAMES[::-1]) if n.split(" (")[0] == a]
    ax_reads.plot([0.04, 0.04], [min(ys) - 0.36, max(ys) + 0.36], color="#888888", lw=0.7, solid_capstyle="butt")
    ax_reads.text(0.1, np.mean(ys), f"{short}\n+ HiFi", va="center", ha="left", fontsize=FS_ANNOT, linespacing=1.1)

# ── Middle: D (HiFi over ONT) | E (hap-mer blob) ──
# The region bars are height-limited by box_aspect, so surplus width inside D is
# dead space; D is narrowed to donut + bar and the width goes to E.
gDE = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.17,
                              width_ratios=[3.05, 2.75])
# hspace must clear the HiFi tick labels before the ONT "Total Error" title
gD = GridSpecFromSubplotSpec(2, 1, subplot_spec=gDE[0, 0], hspace=0.60)
gd_h = GridSpecFromSubplotSpec(1, 2, subplot_spec=gD[0, 0], wspace=0.27, width_ratios=[1.7, 3.5])
gd_o = GridSpecFromSubplotSpec(1, 2, subplot_spec=gD[1, 0], wspace=0.27, width_ratios=[1.7, 3.5])
ax_don_h = fig.add_subplot(gd_h[0, 0]); ax_bar_h = fig.add_subplot(gd_h[0, 1])
ax_don_o = fig.add_subplot(gd_o[0, 0]); ax_bar_o = fig.add_subplot(gd_o[0, 1])
ax_blob = fig.add_subplot(gDE[0, 1])


def _bar(ax, data, title, legend):
    draw_region_bar(ax, data, title=title, legend=legend)
    ax.set_box_aspect(0.52)       # flatter bars suit the wide, short stacked cell
    ax.set_anchor("NW")           # hug the donut, slack on the right


draw_donut(ax_don_h, *hap_pct["HiFi"], platform="HiFi")
_bar(ax_bar_h, region_data["HiFi"], _bar_title("HiFi"), False)
draw_donut(ax_don_o, *hap_pct["ONT"], platform="ONT")
# key drawn once, in the ONT bar — its right-hand columns are empty, whereas the
# HiFi panel needs that corner for the Other-Autosomal annotation.
_bar(ax_bar_o, region_data["ONT"], _bar_title("ONT"), True)
ax_inset = draw_blob(ax_blob)
draw_blob_sizekey(ax_inset)
draw_blob_legend(ax_blob)

# ── Zoom connection lines (donut → bar) ──
fig.canvas.draw()
for ax_don, ax_bar in [(ax_don_h, ax_bar_h), (ax_don_o, ax_bar_o)]:
    for (yA, yB) in ((0.54, 1.0), (0.46, 0.0)):
        ax_don.add_artist(ConnectionPatch(
            xyA=(0.91, yA), xyB=(0.0, yB),
            coordsA="axes fraction", coordsB="axes fraction",
            axesA=ax_don, axesB=ax_bar, color="#BBBBBB", lw=0.6, ls="--",
            clip_on=False, zorder=0))
for ax_bar in (ax_bar_h, ax_bar_o):
    for lbl in ax_bar.get_yticklabels():
        lbl.set_bbox(dict(boxstyle="square,pad=0.1", fc="white", ec="none", zorder=5))
    ax_bar.yaxis.label.set_bbox(dict(boxstyle="square,pad=0.15", fc="white", ec="none", zorder=5))

# ── Panel labels ──
fig.canvas.draw()
add_panel_label(fig, ax_size, "A")
add_panel_label(fig, ax_ng50, "B")
add_panel_label(fig, ax_qv, "C")
_ph = ax_don_h.get_position()
fig.text(ax_size.get_position().x0 - 0.0175, _ph.y1 + 0.012, "D",
         fontsize=FS_PANEL, fontweight="bold", va="bottom", ha="left")
_pb = ax_blob.get_position()
fig.text(_pb.x0 - 0.030, _pb.y1 + 0.012, "E",
         fontsize=FS_PANEL, fontweight="bold", va="bottom", ha="left")

# ── Bottom row: integrity panels (F satellite copy number, G mean regional AQI, H error-free) ──
draw_integrity(fig, outer[2], letters=("F", "G", "H"))

# safety margin around the figure (tight bbox otherwise crops to ~0 — content
# near the edges could be clipped during downstream editing)
plt.rcParams["savefig.pad_inches"] = 0.12
paths = save_fig(fig, str(Path(__file__).resolve().parents[1] / "results/figures/Figure2"))
print("Saved →", ", ".join(Path(p).name for p in paths))
# %%
