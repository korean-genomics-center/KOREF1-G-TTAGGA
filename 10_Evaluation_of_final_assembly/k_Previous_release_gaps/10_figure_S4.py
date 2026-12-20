#!/usr/bin/env python3
"""
10_figure_S4.py — Figure 10.
Gaps of the previous KOREF1 release (KOREF-S1 v2.1) closed in KOREF1-G-TTAGGA: loci, sequence class, relation to N-gaps,
size, and overall agreement of the two assemblies.
Input : tables/beds of 01, 06, 07, 07c, 07e. Output: results/figures/FigureS4.{pdf,svg,tiff,png}
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
ASM, T, P = f"{ROOT}/Results/KOREF_Assembly", f"{A}/results/tables", "FinalASM.KOREF_S1.Trio_Specific"
sys.path.insert(0, f"{ROOT}/10_Shared/17_CodeLib/figure_style")
from grnar_style import apply_style, save_fig, COL, OKABE_ITO  # noqa: E402
apply_style()

CLASSES = ["CenSat", "SD", "Other", "rDNA", "TeloSubtelo", "AcroPArm"]
LABEL = {"CenSat": "Centromeric satellite", "SD": "Segmental duplication", "Other": "Other sequence", "rDNA": "rDNA",
         "TeloSubtelo": "Telomere/subtelomere", "AcroPArm": "Acrocentric short arm, non-satellite"}
SHORT = {**LABEL, "AcroPArm": "Acrocentric, non-satellite"}
COLOR = {"rDNA": OKABE_ITO["vermillion"], "CenSat": OKABE_ITO["blue"], "AcroPArm": OKABE_ITO["purple"],
         "SD": OKABE_ITO["orange"], "TeloSubtelo": OKABE_ITO["green"], "Other": "#3D3D3D"}
HDRC, SVC, BODY, SATC, APPR = "#A9D6F2", "#7B3294", "#EFEFEF", "#C4C4C4", "#A6A6A6"
HAPS = [("hap1", "Paternal", [f"chr{i}" for i in range(1, 23)] + ["chrY"]),
        ("hap2", "Maternal", [f"chr{i}" for i in range(1, 23)] + ["chrX"])]
# (gene in an alignment gap, label, horizontal alignment); position = that alignment gap
GENES = {"Paternal": [("chr1", "SRGAP2B", "", "right"), ("chr1", "NOTCH2NLC", "", "left"), ("chr5", "SMN1", "SMN1, NAIP", "center"), ("chr7", "RASA4", "", "center"),
                      ("chr8", "DEFB4B", "DEFB cluster", "left"), ("chr15", "CHRFAM7A", "", "left"), ("chr16", "SULT1A3", "", "left"), ("chrY", "DAZ3", "DAZ3, DAZ4", "left")],
         "Maternal": [("chr1", "NOTCH2", "", "right"), ("chr1", "NOTCH2NLC", "", "left"), ("chr5", "NAIP", "NAIP, GTF2H2", "center"), ("chr7", "RASA4", "", "center"),
                      ("chr8", "DEFB4B", "DEFB cluster", "left"), ("chr15", "CHRFAM7A", "", "left"), ("chrX", "G6PD", "", "center")]}
MINW = 0.7               # Mb, minimum drawn width of a gap or mark
W, HH = COL["double"], 9.0
EDGE, STRIP, ZEBRA, GRID = "#9AA0A6", "#E3E7EB", "#F4F6F8", "#D9DDE1"

R = pd.read_csv(f"{T}/SuppTable_unaligned_regions_997.tsv", sep="\t")
N = pd.read_csv(f"{T}/SuppTable_prev_Ngaps_filled.tsv", sep="\t")
G = pd.read_csv(f"{T}/genome_partition_vs_previous.tsv", sep="\t")
S = pd.read_csv(f"{T}/hdr_structural_records.tsv", sep="\t")
HF = pd.read_csv(f"{T}/hdr_in_filled_by_class.tsv", sep="\t")
cls = R.groupby("haplotype")[[f"{k}_bp" for k in CLASSES]].sum() / 1e6

fig = plt.figure(figsize=(W, HH))
bg = fig.add_axes([0, 0, 1, 1], zorder=-10); bg.set(xlim=(0, W), ylim=(HH, 0)); bg.axis("off")


def axin(x, y, w, h, **k):
    """axes from the top-left corner, in inches"""
    return fig.add_axes([x / W, 1 - (y + h) / HH, w / W, h / HH], **k)


def card(x, y, w, h, letter="", title="", note=""):
    bg.add_patch(Rectangle((x, y), w, h, fc="white", ec=EDGE, lw=0.6))
    if title:
        bg.add_patch(Rectangle((x, y), w, 0.21, fc=STRIP, ec=EDGE, lw=0.6))
        bg.text(x + 0.06, y + 0.11, letter, fontsize=9, fontweight="bold", va="center")
        bg.text(x + 0.22, y + 0.11, title, fontsize=7, fontweight="bold", va="center")
        bg.text(x + w - 0.06, y + 0.11, note, fontsize=6.3, va="center", ha="right")


def rects(ax, iv, y0, h, color, minw=0.0, z=2):
    """iv: (start, end) in bp"""
    out = []
    for a, b in iv:
        w = max((b - a) / 1e6, minw)
        out.append(Rectangle(((a + b) / 2e6 - w / 2, y0), w, h))
    ax.add_collection(PatchCollection(out, fc=color, ec="none", zorder=z))


# ------------------------------------------------------------------ key: three compartments
KY, KH = 0.04, 0.66
card(0.05, KY, W - 0.10, KH)
XK = [0.05, 3.30, 5.02]
for x in XK[1:]:
    bg.plot([x, x], [KY, KY + KH], color=EDGE, lw=0.6)
for x, t in zip(XK, ("Alignment gap, by sequence class", "Rest of the chromosome", "Tracks under the chromosome")):
    bg.text(x + 0.08, KY + 0.11, t, fontsize=6.3, fontweight="bold", va="center")


def key(x, row, color, label, line=False, ec="none"):
    y = KY + 0.255 + 0.145 * row
    bg.add_patch(Rectangle((x, y - (0.018 if line else 0.042)), 0.15, 0.036 if line else 0.084, fc=color, ec=ec, lw=0.35))
    bg.text(x + 0.20, y, label, fontsize=5.8, va="center")


for i, k in enumerate(CLASSES):
    key(XK[0] + 0.08 + 1.42 * (i // 3), i % 3, COLOR[k], LABEL[k])
key(XK[1] + 0.08, 0, HDRC, "Highly diverged"); key(XK[1] + 0.08, 1, BODY, "Collinear", ec="#666666"); key(XK[1] + 0.08, 2, SATC, "Collinear, satellite")
key(XK[2] + 0.08, 0, "black", "N-gap, placed", True); key(XK[2] + 0.08, 1, APPR, "N-gap, approximate", True)
key(XK[2] + 0.08, 2, SVC, "Inverted, translocated, duplicated", True)

# ------------------------------------------------------------------ A, B
CY, CH, CW = 0.77, 6.17, 3.335
PY, PH = CY + 0.40, CH - 0.40 - 0.28
BT, BHT = -0.17, 0.34           # chromosome bar, in row units
for j, (hap, name, chroms) in enumerate(HAPS):
    x0 = 0.05 + j * (CW + 0.08); n = len(chroms); lim = (n - 0.5, -0.5)
    r_, n_, s_ = R[R.haplotype == name], N[N.haplotype == name], S[S.haplotype == name]
    g_ = G[G.haplotype == name].set_index("chrom")
    card(x0, CY, CW, CH, "AB"[j], f"{name} haplotype", f"{len(r_)} alignment gaps, {r_.length_bp.sum() / 1e6:.1f} Mb")
    zx = axin(x0, PY, CW, PH, zorder=-5); zx.set(xlim=(0, CW), ylim=lim); zx.axis("off")
    for y in range(n):
        if y % 2 == 0: zx.add_patch(Rectangle((0.01, y - 0.5), CW - 0.02, 1, fc=ZEBRA, ec="none"))
    ax = axin(x0 + 0.25, PY, 1.98, PH); bx = axin(x0 + 2.33, PY, 0.46, PH)
    for a in (ax, bx): a.patch.set_visible(False)
    C1, C2 = x0 + 3.02, x0 + 3.29
    for x, t, ha in ((x0 + 0.13, "Chr", "center"), (x0 + 0.25, "Position in KOREF1-G-TTAGGA", "left"), (x0 + 2.33, "Length (Mb)", "left"), (C1, "Gap", "right"), (C2, "Div.", "right")):
        bg.text(x, CY + 0.31, t, fontsize=5.6, fontweight="bold", ha=ha, va="center", color="#333333")
    bg.plot([x0, x0 + CW], [PY, PY], color=EDGE, lw=0.5)
    bg.plot([x0 + 2.28] * 2, [CY + 0.21, PY], color=EDGE, lw=0.5)
    zx.axvline(2.28, color=EDGE, lw=0.5, zorder=3)
    fai = {l.split()[0]: int(l.split()[1]) for l in open(f"{ASM}/Final_Assembly/{P}.{hap}.Reordered.fasta.fai")}
    sat = [l.split("\t") for l in open(f"{ASM}/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/{hap.capitalize()}/{P}.{hap}.Reordered.fasta.rm.cenSat.bed") if not l.startswith("track")]
    pieces = pd.read_csv(f"{A}/results/beds/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.classified.bed", sep="\t", header=None, names=["c", "s", "e", "k", "n"])
    for v in range(50, 251, 50): ax.axvline(v, color=GRID, lw=0.4, zorder=0)
    for v in (10, 20, 30): bx.axvline(v, color=GRID, lw=0.4, zorder=0)
    for y, c in enumerate(chroms):
        ax.add_patch(Rectangle((0, y + BT), fai[c] / 1e6, BHT, fc=BODY, ec="none", zorder=1))
        rects(ax, [(int(p[1]), int(p[2])) for p in sat if p[0] == c], y + BT, BHT, SATC, z=1.5)
        rects(ax, s_[(s_.chrom == c) & (s_.type == "HDR")][["start", "end"]].values, y + BT, BHT, HDRC, z=2)
        rc, pc = r_[r_.chrom == c], pieces[pieces.c == c]
        big = rc[rc.length_bp >= MINW * 1e6]
        for k in CLASSES:
            rects(ax, [(s, e) for s, e in pc[pc.k == k][["s", "e"]].values if ((big.start <= s) & (big.end >= e)).any()], y + BT, BHT, COLOR[k], z=3)
            q = rc[(rc.length_bp < MINW * 1e6) & (rc.main_class == k)]
            rects(ax, q[["start", "end"]].values, y + BT, BHT, COLOR[k], MINW, z=4)
        ax.add_patch(Rectangle((0, y + BT), fai[c] / 1e6, BHT, fc="none", ec="#555555", lw=0.4, zorder=5))
        for exact, col, z in ((False, APPR, 2), (True, "black", 3)):      # track 1: previous N-gaps
            g = n_[(n_.chrom == c) & ((n_.placement != "bracketed") == exact)]
            rects(ax, sorted(set(zip(g.start, g.end))), y + 0.235, 0.085, col, MINW, z)
        q = s_[(s_.chrom == c) & (s_.type != "HDR") & (s_.length_bp >= 10_000)]   # track 2: order / orientation
        rects(ax, q[["start", "end"]].values, y + 0.37, 0.085, SVC, MINW)
        left = 0; tab = rc[[f"{k}_bp" for k in CLASSES]].sum() / 1e6
        for k in CLASSES:
            bx.barh(y, tab[f"{k}_bp"], left=left, height=0.5, color=COLOR[k], lw=0, zorder=2); left += tab[f"{k}_bp"]
        hd = g_.HDR[c] / 1e6
        bx.barh(y, hd, left=left, height=0.5, color=HDRC, lw=0, zorder=2)
        zx.text(0.13, y, c[3:], fontsize=6.5, fontweight="bold", ha="center", va="center")
        zx.text(C1 - x0, y, f"{left:.1f}", fontsize=5.6, ha="right", va="center")
        zx.text(C2 - x0, y, f"{hd:.1f}", fontsize=5.6, ha="right", va="center", color="#666666")
    for c, gene, lab, ha in GENES[name]:
        q = r_[(r_.chrom == c) & r_.protein_coding.fillna("").str.split(",").map(lambda v: gene in v)]
        assert len(q), (name, c, gene)
        x, y = (q.iloc[0].start + q.iloc[0].end) / 2e6, chroms.index(c) + BT
        ax.plot([x, x], [y, y - 0.09], color="black", lw=0.5, zorder=6)
        ax.text(x + {"left": -1, "right": 1, "center": 0}[ha], y - 0.07, lab or gene, fontsize=4.7, style="italic", ha=ha, va="bottom", zorder=6)
    ax.set(xlim=(0, 256), ylim=lim, xlabel="Mb"); bx.set(xlim=(0, 36), ylim=lim, xlabel="Mb")
    ax.set_xticks(range(0, 251, 50)); bx.set_xticks([0, 20]); ax.set_yticks([]); bx.set_yticks([])
    for a in (ax, bx):
        a.tick_params(axis="x", labelsize=6, pad=1.5, length=2); a.xaxis.label.set_size(6.3); a.xaxis.labelpad = 1
        for q in ("top", "right", "left"): a.spines[q].set_visible(a is bx and q == "left")
    # box: class totals, in the free area beside the short chromosomes
    v = cls.loc[name]; tot = v.sum(); bx0, by0, bw, bh = 127, 11.62, 127, 8.76
    ax.add_patch(Rectangle((bx0, by0), bw, bh, fc="white", ec=EDGE, lw=0.6, zorder=7))
    ax.add_patch(Rectangle((bx0, by0), bw, 0.85, fc=STRIP, ec=EDGE, lw=0.6, zorder=7))
    ax.text(bx0 + 4, by0 + 0.45, "Alignment gaps by class", fontsize=5.4, fontweight="bold", va="center", zorder=8)
    ax.text(bx0 + bw - 31, by0 + 1.2, "Mb", fontsize=5.2, ha="right", va="center", color="#555555", zorder=8); ax.text(bx0 + bw - 4, by0 + 1.2, "%", fontsize=5.2, ha="right", va="center", color="#555555", zorder=8)
    for i, k in enumerate(CLASSES):
        yy = by0 + 1.78 + i * 1.18; m = v[f"{k}_bp"]
        if i: ax.plot([bx0 + 4, bx0 + bw - 4], [yy - 0.36] * 2, color=GRID, lw=0.4, zorder=8)
        ax.text(bx0 + 4, yy, SHORT[k], fontsize=5.3, va="center", zorder=8)
        ax.add_patch(Rectangle((bx0 + 4, yy + 0.27), max(62 * m / tot, 0.8), 0.3, fc=COLOR[k], ec="none", zorder=8))
        ax.text(bx0 + bw - 31, yy + 0.42, f"{m:.1f}", fontsize=5.5, ha="right", va="center", zorder=8)
        ax.text(bx0 + bw - 4, yy + 0.42, f"{100 * m / tot:.1f}", fontsize=5.5, ha="right", va="center", zorder=8)

# ------------------------------------------------------------------ C: relation of the two gap types
DY, DH = 7.01, 1.94
card(0.05, DY, 2.23, DH, "C", "Alignment gaps and N-gaps")
cx = axin(0.90, DY + 0.27, 1.32, 1.39)
CTX = [("N-gap, exact", "At an N-gap"), ("N-gap, approximate", "In an interval\nwith N-gaps"), ("beyond previous scaffold end", "Beyond previous\nchromosome end"), ("no N-gap", "No N-gap nearby")]
for y, (k, lab) in enumerate(CTX):
    q = R[R.context == k]; left = 0
    for cl in CLASSES:
        m = q[f"{cl}_bp"].sum() / 1e6; cx.barh(y, m, left=left, color=COLOR[cl], height=0.6, lw=0, zorder=2); left += m
    cx.text(left + 5, y, f"{left:.1f} Mb\n{len(q)} gaps", va="center", fontsize=5.3, linespacing=1.05)
m = HF.total_bp.sum() / 1e6
cx.barh(4.35, m, color=HDRC, height=0.6, lw=0, zorder=2); cx.text(m + 5, 4.35, f"{m:.1f} Mb", va="center", fontsize=5.3)
cx.set_yticks([0, 1, 2, 3, 4.35], [l for _, l in CTX] + ["Highly diverged,\nat an N-gap"], fontsize=5.6)
cx.set(ylim=(4.85, -0.5), xlim=(0, 220), xlabel="Mb"); cx.set_xticks([0, 50, 100, 150])
ysep = DY + 0.27 + 1.39 * (3.68 + 0.5) / 5.35
bg.plot([0.05, 2.28], [ysep, ysep], color=EDGE, lw=0.5)

# ------------------------------------------------------------------ D: size of both gap types
card(2.36, DY, 2.72, DH, "D", "Length in KOREF1-G-TTAGGA")
E = N[N.placement.isin(["within", "between"])].drop_duplicates(["haplotype", "chrom", "start", "end"])
bins = np.arange(0, 8.01, 0.25); dax = []
for k, (D, col, ttl) in enumerate(((R, "length_bp", f"Alignment gaps (n = {len(R)})"), (E, "filled_bp", f"Sequence at placed N-gaps (n = {len(E)})"))):
    dx = axin(2.80, DY + 0.42 + 0.73 * k, 2.08, 0.50); dax.append(dx); bot = np.zeros(len(bins) - 1)
    for cl in CLASSES:
        n, _ = np.histogram(np.log10(D[D.main_class == cl][col].clip(lower=1)), bins)
        dx.bar(bins[:-1], n, width=0.22, bottom=bot, align="edge", color=COLOR[cl], lw=0, zorder=2); bot += n
    dx.set_xlim(0, 8); dx.set_ylim(0, 165); dx.set_yticks([0, 100]); dx.set_ylabel("Count", fontsize=6.3, labelpad=2)
    dx.set_xticks(range(0, 9), ["1 bp", "", "100 bp", "", "10 kb", "", "1 Mb", "", "100 Mb"] if k else [""] * 9)
    bg.text(2.80, DY + 0.34 + 0.73 * k, ttl, fontsize=6, fontweight="bold", va="center")
    md = D[col].median(); dx.plot([np.log10(md)] * 2, [0, 163], color="black", lw=0.8, zorder=3)
    dx.text(6.05, 155, f"median {md / 1e3:.0f} kb", fontsize=5.3, va="top")
    if k:
        dx.plot([np.log10(500)] * 2, [0, 163], color="black", lw=0.8, ls="--", zorder=3)
        dx.text(np.log10(500) - 0.12, 155, "written as\n500 bp in 97%\nof N-gaps", ha="right", va="top", fontsize=5.1, linespacing=1)
ysep = DY + 0.995
bg.plot([2.36, 5.08], [ysep, ysep], color=EDGE, lw=0.5)

# ------------------------------------------------------------------ E: share not collinear
card(5.16, DY, W - 0.05 - 5.16, DH, "E", "Not collinear")
ex = axin(5.55, DY + 0.30, 0.68, 1.46)
t = G.groupby("haplotype").sum(numeric_only=True); SV = ["inversion", "translocation", "duplication"]
for v in range(2, 11, 2): ex.axhline(v, color=GRID, lw=0.4, zorder=0)
for i, name in enumerate(("Paternal", "Maternal")):
    L, b = t.length_bp[name] / 1e6, 0
    parts = [(cls.loc[name, f"{k}_bp"], COLOR[k]) for k in CLASSES] + [(t.HDR[name] / 1e6, HDRC), (t.loc[name, SV].sum() / 1e6, SVC)]
    for m, col in parts:
        ex.bar(i, 100 * m / L, bottom=b, color=col, width=0.66, lw=0, zorder=2); b += 100 * m / L
    ex.text(i, b + 0.15, f"{b:.1f}%", ha="center", va="bottom", fontsize=5.6, fontweight="bold")
    print(name, "not collinear", round(b, 2))
ga, hd, sv = (100 * t.loc["Maternal", k].sum() / t.length_bp["Maternal"] for k in (["alignment_gap"], ["HDR"], SV))
for yy, lab in ((ga / 2, "alignment\ngap"), (ga + hd / 2, "highly\ndiverged"), (ga + hd + sv / 2, "inverted,\ntransl., dup.")):
    ex.text(1.45, yy, lab, fontsize=5.2, va="center", linespacing=1)
ex.set_xticks([0, 1], ["Pat", "Mat"]); ex.set(xlim=(-0.5, 1.4), ylim=(0, 10.6)); ex.set_ylabel("% of haplotype", fontsize=6.3, labelpad=2)
for a in (cx, *dax, ex):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False); a.patch.set_visible(False)
    a.tick_params(labelsize=5.8 if a is not cx else 5.6, length=2, pad=1.5); a.xaxis.label.set_size(6.3); a.xaxis.labelpad = 1
save_fig(fig, f"{A}/results/figures/FigureS4")
