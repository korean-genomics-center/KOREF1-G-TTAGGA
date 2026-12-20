#!/usr/bin/env python3
"""Figure (working number S9): genome-wide Hi-C contact maps of the two haplotypes, side by side.

Source: KOREF1 PBMC Hi-C (2024-11-27, Arima High Coverage HiC Kit), HiCExplorer .h5, KR-balanced, 150 kb, aggregated to 500-kb bins.
The aggregated matrices are cached in figure_2024_hicpro/_data (made from the .h5 on first run; that step needs hicmatrix,
RUN WITH /path/to/conda/envs/hicexplorer_env/bin/python). With the cache present, any Python with numpy and matplotlib works.
Outputs: figure_2024_hicpro/FigureS9.{png,pdf}; a copy at $FIGURE_COPY.{png,pdf} if that is set.
"""
import math, os
from pathlib import Path
import numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = Path(__file__).resolve().parent; W = HERE.parent / "figure_2024_hicpro"; CACHE = W / "_data"
R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
BASE = Path(f"{R}/Results/KOREF_Assembly/Assembly_Evaluation/HiC_Evaluation/HiC_Alignment/NovaSeq_20250113_Arima.MapQ0.4Enz")
H5 = {h: BASE / f"Hap{h}/HiCPro2HiCExplorer/Matrix.Normalized/sample_150000.HiCExplorer.norm.corr_KR.h5" for h in (1, 2)}
COARSE = 500_000; HAPLAB = {1: "Paternal haplotype", 2: "Maternal haplotype"}
INK, INK2 = "#1F2328", "#5A6270"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": .5, "text.color": INK})

def load_coarse(hap):
    cf = CACHE / f"hicpro2024_hap{hap}_{COARSE // 1000}kb.npz"
    if cf.exists():
        z = np.load(cf); return z["C"], list(zip(z["bchrom"].tolist(), z["bstart"].tolist(), z["bend"].tolist()))
    import scipy.sparse as sp
    from hicmatrix import HiCMatrix as hm
    ma = hm.hiCMatrix(str(H5[hap])); M = ma.matrix.tocsr().astype(float); M.data = np.nan_to_num(M.data, nan=0.0, posinf=0.0, neginf=0.0); ci = ma.cut_intervals
    order, end = [], {}
    for c, s, e, *_ in ci:
        if c not in end: order.append(c)
        end[c] = max(end.get(c, 0), int(e))
    off, tot, bounds = {}, 0, []
    for c in order: off[c] = tot; nb = math.ceil(end[c] / COARSE); bounds.append((c, tot, tot + nb)); tot += nb
    idx = np.fromiter((off[c] + int(s) // COARSE for c, s, e, *_ in ci), dtype=np.int64, count=len(ci))
    G = sp.csr_matrix((np.ones(len(ci)), (np.arange(len(ci)), idx)), shape=(len(ci), tot)); C = np.asarray((G.T @ M @ G).todense())
    CACHE.mkdir(parents=True, exist_ok=True); np.savez(cf, C=C, bchrom=np.array([b[0] for b in bounds]), bstart=np.array([b[1] for b in bounds]), bend=np.array([b[2] for b in bounds]))
    return C, bounds

data = {h: load_coarse(h) for h in (1, 2)}
pos = np.concatenate([data[h][0][data[h][0] > 0].ravel() for h in (1, 2)]); vmin, vmax = np.percentile(pos, 50.0), np.percentile(pos, 99.7)
fig = plt.figure(figsize=(7.1, 3.55)); im = None
for k, h in enumerate((1, 2)):
    C, bounds = data[h]; n = C.shape[0]
    ax = fig.add_axes([.045 + k * .455, .075, .385, .385 * 7.1 / 3.55])
    im = ax.imshow(C, cmap="Reds", norm=LogNorm(vmin=vmin, vmax=vmax), interpolation="nearest", extent=[0, n, n, 0], rasterized=True)
    for c, s, e in bounds:
        if s > 0: ax.axvline(s, color="#8A8F98", lw=.25); ax.axhline(s, color="#8A8F98", lw=.25)
    ax.add_patch(plt.Rectangle((0, 0), n, n, fill=False, ec="#333333", lw=.5))
    cen = [(s + e) / 2 for c, s, e in bounds]; lab = [c.replace("chr", "") for c, s, e in bounds]
    # chromosomes 19 to 22 are too short for side-by-side labels: every second one is set lower (x) or further left (y)
    sm = [i for i, (c, s, e) in enumerate(bounds) if c in ("chr19", "chr20", "chr21", "chr22")]
    ax.set_xticks(cen); ax.set_xticklabels([("\n" + l) if i in sm[1::2] else l for i, l in enumerate(lab)], fontsize=4.8, linespacing=.95)
    ax.set_yticks(cen); ax.set_yticklabels([(l + "    ") if i in sm[1::2] else l for i, l in enumerate(lab)], fontsize=4.8)
    ax.tick_params(length=0, pad=1.5); [s.set_visible(False) for s in ax.spines.values()]
    p = ax.get_position(); fig.text(p.x0 - .04, p.y1 + .04, "AB"[k], fontsize=10, fontweight="bold", va="center"); fig.text(p.x0 + p.width / 2, p.y1 + .04, HAPLAB[h], fontsize=8, fontweight="bold", ha="center", va="center")
cax = fig.add_axes([.925, .3, .012, .4]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=5.5, width=.4, length=2); cb.outline.set_linewidth(.4)
cb.set_label("Contacts per 500-kb bin pair\n(KR-balanced, log scale)", fontsize=5.8, labelpad=3)
outs = [W / "FigureS9"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else [])
for o in outs:
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600, facecolor="white")
print("saved", outs)
