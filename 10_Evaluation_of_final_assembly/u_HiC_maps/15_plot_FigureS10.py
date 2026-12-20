#!/usr/bin/env python3
"""Figure (working number S10): intra-chromosomal Hi-C contact maps, both haplotypes in one panel per chromosome.

Each panel holds the paternal matrix above the diagonal and the maternal matrix below it (150 kb, KR-balanced). Each matrix is
stretched to the panel, so the two diagonals meet although the haplotype lengths differ slightly. chrX (maternal only) and chrY
(paternal only) fill one half of their panel. Source: the same PBMC Hi-C (2024) as the genome-wide figure; matrices cached in
figure_2024_hicpro/_data (made from the .h5 on first run; that step needs hicmatrix, RUN WITH /path/to/conda/envs/hicexplorer_env/bin/python).
Outputs: figure_2024_hicpro/FigureS10.{png,pdf}; a copy at $FIGURE_COPY.{png,pdf} if that is set.
"""
import os
from pathlib import Path
import numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = Path(__file__).resolve().parent; W = HERE.parent / "figure_2024_hicpro"; CACHE = W / "_data"
R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
BASE = Path(f"{R}/Results/KOREF_Assembly/Assembly_Evaluation/HiC_Evaluation/HiC_Alignment/NovaSeq_20250113_Arima.MapQ0.4Enz")
H5 = {h: BASE / f"Hap{h}/HiCPro2HiCExplorer/Matrix.Normalized/sample_150000.HiCExplorer.norm.corr_KR.h5" for h in (1, 2)}
RES = 150000; CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]; NC = 6
INK, INK2, PAT, MAT = "#1F2328", "#5A6270", "#C8392F", "#2F6DB5"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": INK})

def load_perchr(hap):
    cf = CACHE / f"hicpro2024_hap{hap}_perchr_{RES // 1000}kb.npz"
    if cf.exists(): z = np.load(cf); return {k: z[k] for k in z.files}
    from hicmatrix import HiCMatrix as hm
    ma = hm.hiCMatrix(str(H5[hap])); M = ma.matrix.tocsr().astype(float); M.data = np.nan_to_num(M.data, nan=0.0, posinf=0.0, neginf=0.0); rg = {}
    for i, (c, s, e, *_) in enumerate(ma.cut_intervals): r = rg.setdefault(c, [i, i]); r[1] = i
    out = {c: np.asarray(M[a:b + 1, a:b + 1].todense()) for c, (a, b) in rg.items()}; CACHE.mkdir(parents=True, exist_ok=True); np.savez(cf, **out); return out

data = {h: load_perchr(h) for h in (1, 2)}
pos = np.concatenate([data[h][c][data[h][c] > 0].ravel() for h in (1, 2) for c in data[h]]); norm = LogNorm(vmin=np.percentile(pos, 50.0), vmax=np.percentile(pos, 99.5))
fig = plt.figure(figsize=(7.1, 5.35)); gs = fig.add_gridspec(4, NC, left=.02, right=.865, top=.955, bottom=.02, wspace=.12, hspace=.2); im = None
for k, c in enumerate(CHR):
    ax = fig.add_subplot(gs[k // NC, k % NC]); ax.set_xlim(0, 1); ax.set_ylim(1, 0); ax.set_box_aspect(1)
    for h, tri in ((1, np.triu), (2, np.tril)):
        if c not in data[h]: continue
        M = data[h][c].astype(float); keep = tri(np.ones_like(M, dtype=bool)); A = np.ma.masked_where(~keep, M)
        im = ax.imshow(A, cmap="Reds", norm=norm, extent=[0, 1, 1, 0], interpolation="nearest", rasterized=True)
    ax.plot([0, 1], [0, 1], color="white", lw=.3)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(.4); s.set_color("#777777")
    ax.set_title(c.replace("chr", "Chr "), fontsize=6.3, fontweight="bold", pad=1.5)
    if k == 0:
        ax.text(.97, .05, "P", color=PAT, fontsize=7, fontweight="bold", ha="right", va="top", transform=ax.transData)
        ax.text(.03, .95, "M", color=MAT, fontsize=7, fontweight="bold", ha="left", va="bottom", transform=ax.transData)
cax = fig.add_axes([.895, .4, .014, .3]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=5.5, width=.4, length=2); cb.outline.set_linewidth(.4)
cb.set_label("Contacts per 150-kb bin pair\n(KR-balanced, log scale)", fontsize=5.8, labelpad=2)
fig.text(.885, .36, "Upper triangle:\npaternal (P)\nLower triangle:\nmaternal (M)", fontsize=5.8, color=INK2, va="top", linespacing=1.2)
outs = [W / "FigureS10"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else [])
for o in outs:
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600, facecolor="white")
print("saved", outs)
