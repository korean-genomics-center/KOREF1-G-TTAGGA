#!/usr/bin/env python3
"""Figure (working S3), laid out as a table: one row per chromosome; for each haplotype the length of the telomeric array at both ends and the repeat density in the terminal 1-kb windows.
Length = canonical repeats (tidk, both strands) in the terminal 100 kb x 6 bp, as in the text. Output: results/figures/Figure_telomere_table.{png,pdf}, copy at $FIGURE_COPY."""
import os
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
A = Path(__file__).resolve().parent; I = A.parent.parent / "manuscript/publication/Figures/Supplementary/_data"; D = pd.read_csv(I / "telomere_overview.tsv", sep="\t"); W = pd.read_csv(I / "telomere_density.tsv", sep="\t")
mpl.rcParams.update({"font.family": "Arial", "font.size": 6.8, "pdf.fonttype": 42, "text.color": "#1F2328"}); INK2 = "#5A6270"
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]; N = 15; BG = "#F1F2F4"; nrm = Normalize(0, 1000 / 6)      # a 1-kb window holds at most 167 repeats
CM = {"fwd": LinearSegmentedColormap.from_list("f", [BG, "#8DB8DE", "#1D4F91"]), "rev": LinearSegmentedColormap.from_list("r", [BG, "#F2B48A", "#C2511A"])}
low = sorted(np.r_[D.p_total, D.q_total])[2]; RH = .126; FH = 24 * RH + .98; fig = plt.figure(figsize=(7.1, FH)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 7.1); ax.set_ylim(FH, 0); ax.axis("off"); top = .56
w = .066; X = {"Hap1_Paternal": .62, "Hap2_Maternal": 3.92}; PW = N * w; inside = []
def cells(x0, y, d, flip):      # window 0 is the chromosome end
    for k, (f, r) in enumerate(d):
        s = "fwd" if f >= r else "rev"; ax.add_patch(Rectangle((x0 + (N - 1 - k if flip else k) * w, y + .014), w * .94, RH - .028, fc=CM[s](nrm(f + r)), lw=0))
for hp, lab in (("Hap1_Paternal", "Paternal haplotype"), ("Hap2_Maternal", "Maternal haplotype")):
    x = X[hp]; xs = x + .38; xq = xs + PW + .22; xl = xq + PW + .34; ax.text((x + xl) / 2, .13, lab, ha="center", va="center", fontweight="bold", fontsize=7.6); ax.plot([x, xl], [.235, .235], color="#1F2328", lw=.6)
    for a, t in ((xs + PW / 2, "Short-arm end"), (xq + PW / 2, "Long-arm end")): ax.text(a, .335, t, ha="center", va="center", fontweight="bold", fontsize=6.6)
    for a, h in ((x + .31, "right"), (xl, "right")): ax.text(a, .46, "kb", ha=h, va="center", fontsize=6.2, color=INK2)
    for a, t in ((xs, "0"), (xs + PW, f"{N} kb"), (xq, f"{N} kb"), (xq + PW, "0")): ax.text(a, .46, t, ha="left" if a in (xs, xq) else "right", va="center", fontsize=5.6, color=INK2)
    for i, c in enumerate(CH):
        y = top + i * RH; o = D[(D.haplotype == hp) & (D.chrom == c)]
        if not len(o): ax.text(x + .31, y + RH / 2, "–", ha="right", va="center", color=INK2); ax.text(xl, y + RH / 2, "–", ha="right", va="center", color=INK2); continue
        for arm, xn, x0 in (("p", x + .31, xs), ("q", xl, xq)):
            n = int(o[arm + "_total"].iloc[0]); d = W[(W.haplotype == hp) & (W.chrom == c) & (W.arm == arm)].sort_values("idx"); v = d[["fwd", "rev"]].to_numpy(); v = v if arm == "p" else v[::-1]; inside.append(v[:N].sum() / n)
            if n <= low: ax.add_patch(Rectangle((xn - .25, y + .01), .28, RH - .02, fc="#DADCE0", lw=0))
            ax.text(xn, y + RH / 2, f"{n * .006:.1f}", ha="right", va="center", fontweight="bold" if n <= low else "normal"); cells(x0, y, v[:N], arm == "q"); assert (v[:3, 0].sum() > v[:3, 1].sum()) == (arm == "p"), (hp, c, arm)      # orientation
for i, c in enumerate(CH): ax.text(.1, top + (i + .5) * RH, "Chr " + c[3:], va="center", fontweight="bold")
b = top + 24 * RH
for y, l in ((.04, 1), (.53, .6), (b + .03, 1)): ax.plot([.08, 7.0], [y, y], color="#1F2328", lw=l)
y = b + .2
for x, s, t in ((.62, "fwd", "CCCTAA"), (2.85, "rev", "TTAGGG")):
    ax.imshow(np.linspace(0, 1, 100)[None], cmap=CM[s], extent=[x, x + .9, y + .05, y - .05], aspect="auto"); ax.text(x + .95, y, f"{t} repeats per kb (0–167)", va="center", fontsize=6.2)
ax.add_patch(Rectangle((5.1, y - .05), .22, .1, fc="#DADCE0", lw=0)); ax.text(5.37, y, "three shortest arrays", va="center", fontsize=6.2); ax.set_xlim(0, 7.1); ax.set_ylim(FH, 0)
print("share of the counted repeats inside the drawn windows: min %.3f median %.3f" % (min(inside), np.median(inside)), "low", low * .006)
for o in [A / "results/figures/Figure_telomere_table"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else []):
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600, facecolor="white")
