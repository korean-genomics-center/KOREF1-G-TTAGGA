#!/usr/bin/env python3
"""GCI figure: HiFi and ONT reads close different breaks. A scores by read type, B breaks by location, C three example loci, D the breaks that remain.
Inputs: results/breaks.tsv, depth_*.tsv, the .gci files; published scores of CHM13 and CN1 from the benchmark table of GCI (github.com/yeeus/GCI)."""
import os, re
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
A = Path(__file__).resolve().parent.parent; O = A / "results"; G = "/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result"
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial", "font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": "#1F2328", "axes.labelcolor": "#1F2328", "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
CH, CO, CB, INK2 = "#E08A1E", "#2F6DB5", "#1F2328", "#5A6270"; S = {}
for h, t in ((1, "p0a"), (2, "m0a")):
    x = open(f"{G}/Hap{h}/GCI_Result.hap{h}.HiFi_ONT.Winnowmap2_Minimap2.triobin_{t}.gci").read().split("Chromosome\t")[1:]; S[h] = [{l.split("\t")[0]: l.split("\t") for l in b.split("\n") if l.count("\t") == 5 and l[:3] in ("chr", "Gen")} for b in x]; assert len(S[h]) == 3
gen = {h: [float(b["Genome"][5]) for b in S[h]] for h in S}; print(gen)
D = pd.read_csv(O / "breaks.tsv", sep="\t", keep_default_na=False); fig = plt.figure(figsize=(7.1, 7.35)); L = lambda x, y, s, t: (fig.text(x, y, s, fontsize=10, fontweight="bold", va="top"), fig.text(x + .027, y - .001, t, fontsize=8, fontweight="bold", va="top"))
# A
L(.01, .992, "A", "HiFi reads alone do not carry continuity"); ax = fig.add_axes([.105, .755, .335, .18])
R = [("KOREF1, paternal", gen[1]), ("KOREF1, maternal", gen[2]), ("T2T-CHM13", [41.8259, 87.0425, 87.0425]), ("CN1, paternal", [22.4743, 63.0391, 77.8956]), ("CN1, maternal", [22.8391, 51.5398, 66.7940])]
for i, (n, v) in enumerate(R):
    ax.plot([v[0], max(v)], [i, i], color="#D5D9DF", lw=2.4, zorder=1, solid_capstyle="round"); ax.plot(v[0], i, "o", ms=5.5, color=CH, zorder=3); ax.plot(v[1], i, "o", ms=5.5, color=CO, zorder=3); ax.plot(v[2], i, "D", ms=7.5, mfc="none", mec=CB, mew=1, zorder=4)
    ax.text(v[0] - 3, i, f"{v[0]:.1f}", ha="right", va="center", fontsize=6.2, color=CH); ax.text(v[2] + 3.4, i, f"{v[2]:.1f}", ha="left", va="center", fontsize=6.4, fontweight="bold"); ax.text(v[1] - (4.6 if v[2] - v[1] < .5 else 3), i, f"{v[1]:.1f}", ha="right", va="center", fontsize=6.2, color=CO)
ax.set_ylim(4.6, -.6); ax.set_yticks(range(5)); ax.set_yticklabels([r[0].replace(", ", "\n") for r in R], fontsize=6.6); [t.set_fontweight("bold") for t in ax.get_yticklabels()[:2]]; ax.set_xlim(0, 100); ax.set_xlabel("GCI score (0 to 100)", labelpad=2); ax.spines[["top", "right"]].set_visible(False); ax.tick_params(axis="y", length=0)
fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=5, color=CH, label="HiFi only"), Line2D([], [], marker="o", ls="", ms=5, color=CO, label="ONT only"), Line2D([], [], marker="D", ls="", ms=6, mfc="none", mec=CB, label="Both")], loc="center", bbox_to_anchor=(.27, .951), ncol=3, frameon=False, fontsize=6.6, handletextpad=.2, columnspacing=1.4)
# B
L(.49, .992, "B", "Each read type closes breaks that the other leaves"); bx = fig.add_axes([.655, .742, .335, .212]); bx.axis("off"); bx.set_xlim(0, 3); bx.set_ylim(4.95, -.75)
sat, sdu = D.satellite != "", D.sd_bp > 0; inn = D.place == "internal"; rows = [("Chromosome ends", ~inn), ("Centromeric and\nacrocentric satellite", inn & sat), ("Segmental duplication", inn & ~sat & sdu), ("Other sequence", inn & ~sat & ~sdu)]; ks = ("HiFi", "ONT", "both"); cm = {"HiFi": CH, "ONT": CO, "both": CB}
for j, k in enumerate(ks): bx.text(j + .5, -.32, {"HiFi": "HiFi only", "ONT": "ONT only", "both": "Both"}[k], ha="center", va="center", fontsize=7, fontweight="bold", color=cm[k])
def cell(i, j, n, sub, k):
    a = 0 if n == 0 else .13 + .5 * min(1, np.log10(n + 1) / 2.45); bx.add_patch(Rectangle((j + .03, i + .05), .94, .9, fc=(*mpl.colors.to_rgb(cm[k]), a * (.6 if k == "both" else 1)) if n else "#F4F5F7", ec="none")); bx.text(j + .5, i + (.39 if sub else .5), f"{n}", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1F2328" if n else "#8A929E"); bx.text(j + .5, i + .74, sub, ha="center", va="center", fontsize=5.8, color=INK2 if n else "#8A929E")
for i, (n, m) in enumerate(rows):
    bx.text(-.06, i + .5, n, ha="right", va="center", fontsize=6.6, linespacing=1.05)
    for j, k in enumerate(ks): d = D[m & (D.reads == k)]; b = d.bp.sum(); cell(i, j, len(d), (f"{b / 1e6:.1f} Mb" if b >= 1e6 else f"{b / 1e3:.0f} kb" if b >= 9500 else f"{b / 1e3:.1f} kb") if len(d) else "", k)
bx.plot([-1.42, 3], [4.06, 4.06], color="#8A929E", lw=.6, clip_on=False); bx.text(-.06, 4.58, "Protein-coding genes\nhit by a break", ha="right", va="center", fontsize=6.6, fontweight="bold", linespacing=1.05)
for j, k in enumerate(ks): cell(4.12, j, len({g for s in D[D.reads == k].genes for g in s.split(",") if g}), "", k)
# C
L(.01, .69, "C", "Three examples on the paternal haplotype"); dp = pd.concat([pd.read_csv(O / f"depth_{t}.tsv", sep="\t", header=None, names="locus chrom start end reads depth".split()) for t in ("hifi", "nano")])
E = [("LPA", "ONT reads span what HiFi reads cannot", r"chr6 (Mb), $\it{LPA}$ gene", 1e6, (160.3, 160.43)), ("end", "HiFi reads reach the end, ONT reads do not", "chrY (kb), short-arm end", 1e3, (0, 24)), ("HSat2", "Neither read type is placed with confidence", "chr1 (Mb), HSat2 array", 1e6, (136.15, 136.56))]
for c, (k, t, xl, u, lim) in enumerate(E):
    x0 = .062 + c * .325; d = dp[dp.locus == k]; ch = {"LPA": "chr6", "end": "chrY", "HSat2": "chr1"}[k]; fig.text(x0 - .002, .652, t, fontsize=6.7, fontweight="bold")
    for r, (rd, nm, col, key) in enumerate((("hifi", "HiFi", CH, "HiFi"), ("nano", "ONT", CO, "ONT"))):
        a = fig.add_axes([x0, .548 - r * .105, .275, .09]); v = d[d.reads == rd].sort_values("start"); a.fill_between(np.r_[v.start, v.end.iloc[-1]] / u, np.r_[v.depth, v.depth.iloc[-1]], step="post", color=col, lw=0, alpha=.85); a.set_xlim(lim); a.set_ylim(0, v.depth.max() * 1.25); a.spines[["top", "right"]].set_visible(False)
        for _, b in D[(D.hap == 1) & (D.chrom == ch) & (D.reads == key) & (D.end / u > lim[0]) & (D.start / u < lim[1])].iterrows(): q0, q1 = max(b.start / u, lim[0]), min(b.end / u, lim[1]); a.axvspan(q0, q1, color="#C8392F", alpha=.16, lw=0); a.plot([q0, q1], [0, 0], color="#C8392F", lw=2.4, clip_on=False, solid_capstyle="butt", zorder=5)
        a.text(.985, .93, nm, transform=a.transAxes, ha="right", va="top", fontsize=6.8, fontweight="bold", color=col, bbox=dict(fc="white", ec="none", alpha=.8, pad=.8)); a.locator_params(axis="y", nbins=3); a.tick_params(labelsize=6)
        a.locator_params(axis="x", nbins=5); a.ticklabel_format(useOffset=False, axis="x")
        if r == 0: a.tick_params(labelbottom=False)
        else: a.set_xlabel(xl, fontsize=6.6, labelpad=1.5)
    if k == "LPA": w = D[(D.hap == 1) & (D.chrom == "chr6") & (D.reads == "HiFi") & (D.start > 160.3e6) & (D.end < 160.43e6)]; print(w[["start", "end", "bp"]])
fig.text(.012, .545, "Read depth", rotation=90, va="center", fontsize=7)
# D
L(.01, .375, "D", "The 26 remaining breaks lie in satellites, and their position, not their length, sets the score"); tx = fig.add_axes([.01, .012, .98, .333]); tx.axis("off"); tx.set_xlim(0, 100); NM = {"active": "active αSat", "mon": "monomeric αSat", "ct": "centromeric transition", "cenSat": "other satellite", "bSat": "βSat"}
B = D[(D.reads == "both") & inn]; T = [(h, c, d) for (h, c), d in B.groupby(["hap", "chrom"])]; T.sort(key=lambda x: (x[0], int(x[1][3:]))); tx.set_ylim(len(T) + .1, -1.35); X = (0, 18, 27, 50, 67); hd = ("Chromosome", "Breaks", "Sequence without support", "", "GCI score")
for x, s in ((0, "Chromosome"), (21.5, "Breaks"), (27, "Sequence without support (kb)"), (53, "Repeat class, largest first"), (81, "GCI score of the chromosome")): tx.text(x, -.75, s, fontsize=6.8, fontweight="bold", va="center", ha="right" if s == "Breaks" else "left")
tx.plot([0, 100], [-.2, -.2], color="#30363D", lw=.8); mx = max(d.bp.sum() for *_, d in T)
for i, (h, c, d) in enumerate(T):
    y = i + .35; col = "#C8392F" if h == 1 else "#2F6DB5"; sc = float(S[h][2][c][5]); kb = d.bp.sum() / 1e3
    if i % 2: tx.add_patch(Rectangle((0, i - .12), 100, .96, fc="#F6F7F9", ec="none", zorder=0))
    tx.text(0, y, f"{c}", fontsize=7, fontweight="bold", va="center"); tx.text(6.5, y, "paternal" if h == 1 else "maternal", fontsize=6.6, va="center", color=INK2); tx.text(21.5, y, len(d), fontsize=7, va="center", ha="right")
    tx.add_patch(Rectangle((27, i + .08), 17 * kb / (mx / 1e3), .55, fc="#8C939D", ec="none")); tx.text(27.8 + 17 * kb / (mx / 1e3), y, f"{kb:,.0f}", fontsize=6.6, va="center")
    g = d.groupby("satellite").bp.sum().sort_values(ascending=False); tx.text(53, y, ", ".join(NM.get(s, s) for s in g.index[:3]) + (", others" if len(g) > 3 else ""), fontsize=6.6, va="center"); tx.add_patch(Rectangle((81, i + .08), 13, .55, fc="#E9ECF0", ec="none")); tx.add_patch(Rectangle((81, i + .08), .13 * sc, .55, fc=CB, ec="none", alpha=.75)); tx.text(95, y, f"{sc:.1f}", fontsize=6.8, va="center", fontweight="bold"); print(h, c, len(d), kb, sc, dict(g))
for o in [O / "Figure_GCI"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else []):
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=400, facecolor="white")
