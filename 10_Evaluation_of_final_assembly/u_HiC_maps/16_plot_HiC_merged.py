#!/usr/bin/env python3
"""Figure (working number S9, merged with S10): Hi-C contact maps of both haplotypes, genome-wide and per chromosome.

Every map is split along its diagonal: paternal haplotype above (red), maternal haplotype below (blue), each triangle outlined in its colour.
A  Genome-wide, 500-kb bins. Both haplotypes share one set of chromosome slots (the longer homologue sets the width, the shorter one is stretched to it);
   the slot of the chromosome that a haplotype lacks (X paternal, Y maternal) is hatched.
B  Every chromosome, 150-kb bins, each matrix stretched to the panel. One grid of 6 x 7 cells: A covers 4 x 4 cells, the 24 panels of B fill the cells to its right and below, the keys the last two.
Inputs : figure_2024_hicpro/_data/*.npz, the matrices cached by scripts 14 and 15 (PBMC Hi-C of 2024-11-27, KR-balanced).
Outputs: figure_2024_hicpro/Figure_HiC_merged.{png,pdf}; a copy at $FIGURE_COPY.{png,pdf} if that is set.
"""
import os
from pathlib import Path
import numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Polygon
W = Path(__file__).resolve().parent.parent / "figure_2024_hicpro"; CACHE = W / "_data"
INK, INK2, PAT, MAT = "#1F2328", "#5A6270", "#C8392F", "#2F6DB5"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": INK, "hatch.linewidth": .3})
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]; HAP = ((1, "Paternal", PAT, "Reds"), (2, "Maternal", MAT, "Blues"))
FW, FH = 7.1, 8.62; fig = plt.figure(figsize=(FW, FH))

def triangles(ax, M, norm, gap, lw, side):
    """M[h]: square matrix or None; unit square of `side` inches, the two triangles moved apart by `gap`; the outline runs outside the data"""
    out = {}; o = lw / 72 / side / 2
    for h, _, col, cm in HAP:
        d = gap if h == 1 else -gap; v = [(d, -d), (1 + d, -d), (1 + d, 1 - d)] if h == 1 else [(d, -d), (d, 1 - d), (1 + d, 1 - d)]
        if M[h] is not None:
            n = M[h].shape[0]; keep = np.triu(np.ones((n, n), bool)) if h == 1 else np.tril(np.ones((n, n), bool))
            out[h] = ax.imshow(np.ma.masked_where(~keep | ~(M[h] > 0), M[h]), cmap=cm, norm=norm, extent=[d, 1 + d, 1 - d, -d], interpolation="nearest", rasterized=True)
            out[h].set_clip_path(Polygon(v, closed=True, transform=ax.transData))
            b = [(d - 3 * o, -d - o), (1 + d + o, -d - o), (1 + d + o, 1 - d + 3 * o)] if h == 1 else [(d - o, -d - 3 * o), (d - o, 1 - d + o), (1 + d + 3 * o, 1 - d + o)]
            ax.add_patch(Polygon(b, closed=True, fill=False, ec=col, lw=lw, joinstyle="miter", zorder=5))
    ax.set_xlim(-gap - 2 * o, 1 + gap + 2 * o); ax.set_ylim(1 + gap + 2 * o, -gap - 2 * o); ax.axis("off"); return out

# ---- A: one set of chromosome slots for both haplotypes
G = {}
for h, *_ in HAP: z = np.load(CACHE / f"hicpro2024_hap{h}_500kb.npz"); G[h] = (z["C"], {c: (int(s), int(e)) for c, s, e in zip(z["bchrom"].tolist(), z["bstart"], z["bend"])})
size = {c: max(G[h][1][c][1] - G[h][1][c][0] for h in (1, 2) if c in G[h][1]) for c in CHR}; off, tot = {}, 0
for c in CHR: off[c] = tot; tot += size[c]
A = {}
for h in (1, 2):
    C, b = G[h]; ix = np.full(tot, -1)
    for c in CHR:
        if c in b: s, e = b[c]; ix[off[c]:off[c] + size[c]] = s + np.floor((np.arange(size[c]) + .5) * (e - s) / size[c]).astype(int)
    X = C[np.ix_(np.maximum(ix, 0), np.maximum(ix, 0))].copy(); X[ix < 0] = 0; X[:, ix < 0] = 0; A[h] = X
pos = np.concatenate([G[h][0][G[h][0] > 0].ravel() for h in (1, 2)]); nA = LogNorm(np.percentile(pos, 50), np.percentile(pos, 99.7))
S = 4.36; gA = .005; ax = fig.add_axes([.29 / FW, 1 - (.63 + S) / FH, S / FW, S / FH]); im = triangles(ax, A, nA, gA, 1.4, S)
for c in CHR[1:]:
    q = off[c] / tot
    ax.plot([q + gA, 1 + gA], [q - gA] * 2, color="#8A8F98", lw=.3, zorder=4); ax.plot([q + gA] * 2, [-gA, q - gA], color="#8A8F98", lw=.3, zorder=4)      # paternal half
    ax.plot([-gA, q - gA], [q + gA] * 2, color="#8A8F98", lw=.3, zorder=4); ax.plot([q - gA] * 2, [q + gA, 1 + gA], color="#8A8F98", lw=.3, zorder=4)      # maternal half
x0, x1, y0, y1 = (off["chrX"] / tot, (off["chrX"] + size["chrX"]) / tot, off["chrY"] / tot, 1)
h_ = dict(fc="#F3F4F6", ec="#B4BAC3", hatch="//////", lw=0, zorder=3)
ax.add_patch(Polygon([(x0 + gA, -gA), (x1 + gA, -gA), (x1 + gA, x1 - gA), (x0 + gA, x0 - gA)], **h_)); ax.add_patch(Polygon([(x1 + gA, x0 - gA), (1 + gA, x0 - gA), (1 + gA, x1 - gA), (x1 + gA, x1 - gA)], **h_))
ax.add_patch(Polygon([(-gA, y0 + gA), (y0 - gA, y0 + gA), (y1 - gA, y1 + gA), (-gA, y1 + gA)], **h_))
for i, c in enumerate(CHR):
    m = (off[c] + size[c] / 2) / tot; k = .023 if c in ("chr20", "chr22") else 0; l = c[3:]
    ax.text(m + gA, -gA - .008 - k, l, ha="center", va="bottom", fontsize=6.2, color=PAT if c != "chrX" else "#B4BAC3"); ax.text(-gA - .008 - k, m + gA, l, ha="right", va="center", fontsize=6.2, color=MAT if c != "chrY" else "#B4BAC3")
def head(x, l, t): fig.text(x / FW, 1 - .1 / FH, l, fontsize=11, fontweight="bold", va="center"); fig.text((x + .2) / FW, 1 - .1 / FH, t, fontsize=8.5, fontweight="bold", va="center")
head(.06, "A", "Whole genome: every chromosome is one continuous diagonal")

# ---- B: one panel per chromosome, right of A and below it
D = {h: np.load(CACHE / f"hicpro2024_hap{h}_perchr_150kb.npz") for h in (1, 2)}; D = {h: {c: z[c].astype(float) for c in z.files} for h, z in D.items()}
pos = np.concatenate([v[v > 0].ravel() for h in (1, 2) for v in D[h].values()]); nB = LogNorm(np.percentile(pos, 50), np.percentile(pos, 99.5)); ims = {}
s, px, py = 1.0, 1.18, 1.175; X0, T0, T1 = .1, .465, .465 + 4 * 1.175 + .06; head(X0 + 4 * px - .02, "B", "Each chromosome")
CELL = [(X0 + q * px, T0 + r * py) for r in range(4) for q in (4, 5)] + [(X0 + q * px, T1 + r * py) for r in range(3) for q in range(6)]
for c, (x, y) in zip(CHR, CELL):
    a = fig.add_axes([x / FW, 1 - (y + s) / FH, s / FW, s / FH]); M = {h: D[h].get(c) for h in (1, 2)}; ims |= triangles(a, M, nB, .015, .9, s); d = .015
    if M[1] is None: a.add_patch(Polygon([(d, -d), (1 + d, -d), (1 + d, 1 - d)], **h_))
    if M[2] is None: a.add_patch(Polygon([(-d, d), (-d, 1 + d), (1 - d, 1 + d)], **h_))
    a.set_title("Chr " + c[3:], fontsize=7, fontweight="bold", pad=2)

# ---- keys in the last two cells
x, y = CELL[24]; u = .74; k = fig.add_axes([(x + .0) / FW, 1 - (y + u) / FH, u / FW, u / FH]); k.set_xlim(-.06, 1.06); k.set_ylim(1.06, -.06); k.axis("off")
k.add_patch(Polygon([(.04, -.04), (1.04, -.04), (1.04, .96)], fc="#FBDAD2", ec=PAT, lw=1.2)); k.add_patch(Polygon([(-.04, .04), (-.04, 1.04), (.96, 1.04)], fc="#D6E4F3", ec=MAT, lw=1.2))
k.text(.71, .28, "P", ha="center", va="center", fontsize=9, fontweight="bold", color=PAT); k.text(.27, .75, "M", ha="center", va="center", fontsize=9, fontweight="bold", color=MAT)
fig.text((x + .02) / FW, 1 - (y + .80) / FH, "P, paternal\nM, maternal", fontsize=6.2, va="top", linespacing=1.25)
fig.text((x + .98) / FW, 1 - (y - .03) / FH, "KR-balanced contacts per bin pair", fontsize=6.2, va="center")
for i, (im_, t) in enumerate(((im, "A, 500-kb bins"), (ims, "B, 150-kb bins"))):
    b = y + .20 + i * .41; fig.text((x + .98) / FW, 1 - (b - .05) / FH, t, fontsize=6, va="center", color=INK2)
    for j, h in enumerate((1, 2)):
        c = fig.add_axes([(x + .98) / FW, 1 - (b + .08 + j * .075) / FH, 1.17 / FW, .065 / FH]); cb = fig.colorbar(im_[h], cax=c, orientation="horizontal"); cb.outline.set_linewidth(.3); cb.ax.minorticks_off()
        cb.ax.tick_params(labelsize=5.8, width=.4, length=2, pad=1)
        if j == 0: cb.set_ticks([])
fig.patches.append(plt.Rectangle(((x + .98) / FW, 1 - (y + 1.04) / FH), .16 / FW, .1 / FH, transform=fig.transFigure, fc="#F3F4F6", ec="#B4BAC3", hatch="//////", lw=.3)); fig.text((x + 1.2) / FW, 1 - (y + .99) / FH, "chromosome absent", fontsize=6.2, va="center")
out = [W / "Figure_HiC_merged"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else [])
for o in out:
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600, facecolor="white")
print("saved", *out)
