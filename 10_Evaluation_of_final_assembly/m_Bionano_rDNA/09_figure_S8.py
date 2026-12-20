#!/usr/bin/env python3
"""09_figure_S8.py - Figure 13: how far Bionano, OpGen and ONT support each rDNA array.
Input: results/tables/figS8_{support,molecules}.tsv (script 08), rdna_tiling_summary.tsv. Output: results/figures/FigureS8.*"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle, Polygon

A = Path(__file__).resolve().parents[1]
sys.path.insert(0, "/path/to/KOREF/10_Shared/17_CodeLib/figure_style")
from grnar_style import apply_style, save_fig, COL  # noqa: E402
apply_style()
T = A / "results/tables"
S = pd.read_csv(T / "figS8_support.tsv", sep="\t"); M = pd.read_csv(T / "figS8_molecules.tsv", sep="\t")
TL = pd.read_csv(T / "rdna_tiling_summary.tsv", sep="\t").set_index("array_id")
PF = ["Bionano", "OpGen", "ONT"]
C = {"Bionano": "#0072B2", "OpGen": "#D55E00", "ONT": "#009E73"}
LT = {"Bionano": "#B5D5EA", "OpGen": "#F5CDB2", "ONT": "#B0DFD0"}
W, HH = COL["double"], 9.0
EDGE, STRIP, INK2, RD = "#9AA0A6", "#E3E7EB", "#555555", "#F3E6EE"
ids = {(r.parent, r.chrom, r.assembled_bp): r.array_id for r in S.itertuples()}
def find(par, ch, n=0):
    return sorted((k[2], v) for k, v in ids.items() if k[0] == par and k[1] == ch)[n][1]
P222, P221 = find("pat", "chr22", 0), find("pat", "chr22", 1)     # 278 kb = second array, 446 kb = first
GROUPS = [
    ("Verified end to end: single molecules or reads cross the array, and their length matches the assembly", "#2E7D4F", "#E4F1E8",
     [find("pat", "chr14"), find("pat", "chr21"), find("mat", "chr14"), find("mat", "chr13"), P222]),
    ("Crossed by one molecule, but length estimates differ by about one 45S unit", "#B7791F", "#FBF1DC", [find("pat", "chr13")]),
    ("Difficult: junctions supported on both sides, no molecule crosses the array, length is a lower bound", "#A23B3B", "#F8E6E4",
     [P221, find("pat", "chr15"), find("mat", "chr15"), find("mat", "chr22"), find("mat", "chr21")])]
NAME = {i: f"{'Paternal' if i[:4] == 'hap1' else 'Maternal'} {i.split('__')[1].split('_')[0]}" for i in ids.values()}
NAME[P221] += " (array 1)"; NAME[P222] += " (array 2)"
LC = {find("pat", "chr13"): "L", find("pat", "chr15"): "L", P221: "R"}      # flank that belongs to a low-confidence interval

fig = plt.figure(figsize=(W, HH))
bg = fig.add_axes([0, 0, 1, 1], zorder=-10); bg.set(xlim=(0, W), ylim=(HH, 0)); bg.axis("off")
def axin(x, y, w, h, **k): return fig.add_axes([x / W, 1 - (y + h) / HH, w / W, h / HH], **k)
def card(x, y, w, h, letter, title):
    bg.add_patch(Rectangle((x, y), w, h, fc="white", ec=EDGE, lw=0.6))
    bg.add_patch(Rectangle((x, y), w, 0.22, fc=STRIP, ec=EDGE, lw=0.6))
    bg.text(x + 0.06, y + 0.115, letter, fontsize=9, fontweight="bold", va="center")
    bg.text(x + 0.22, y + 0.115, title, fontsize=7, fontweight="bold", va="center")

# ---------------------------------------------------------------- key
X0, XW = 0.05, W - 0.10
ky = 0.14
bg.add_patch(Rectangle((0.10, ky - 0.045), 0.42, 0.09, fc="#555555", ec="none")); bg.text(0.58, ky, "crosses the whole array", fontsize=6.3, va="center")
bg.add_patch(Polygon([(2.00, ky - .045), (2.30, ky - .045), (2.38, ky), (2.30, ky + .045), (2.00, ky + .045)], fc="#CFCFCF", ec="#555555", lw=0.5))
bg.text(2.44, ky, "deepest reach from one flank", fontsize=6.3, va="center")
bg.add_patch(Rectangle((4.10, ky - 0.05), 0.2, 0.10, fc=RD, ec="none")); bg.text(4.35, ky, "rDNA array", fontsize=6.3, va="center")
bg.add_patch(Rectangle((5.05, ky - 0.05), 0.2, 0.10, fc="white", ec="#777777", lw=0.4, hatch="//////")); bg.text(5.30, ky, "flank in a low-confidence interval", fontsize=6.3, va="center")

# ---------------------------------------------------------------- A
YA = 0.28
RH, GH, LH = 0.361, 0.195, 0.104
HA = 0.22 + 0.24 + 3 * GH + 11 * RH + 0.05
card(X0, YA, XW, HA, "A", "Support for each of the eleven assembled rDNA arrays")
XL, XT, TW, FL = 0.16, 1.95, 3.06, 0.24            # label, track (array) start, width, flank stub
XN = [5.52, 5.96, 6.40]
y = YA + 0.22 + 0.12
for xx, t, ha in ((XL, "Array (assembled length)", "left"), (XT + TW / 2, "Assembled array, 0–100% of its length", "center")):
    bg.text(xx, y, t, fontsize=6.3, va="center", ha=ha, color=INK2)
bg.text(XT - 0.03, y, "distal", fontsize=6, va="center", ha="right", color=INK2, style="italic"); bg.text(XT + TW + 0.03, y, "proximal", fontsize=6, va="center", color=INK2, style="italic")
for xx, t in zip(XN, ("distal\njunction", "cross\narray", "proximal\njunction")):
    bg.text(xx + 0.06, y, t, fontsize=5.6, va="center", ha="center", color=INK2, linespacing=0.9)
y = YA + 0.22 + 0.24
def arrow(x0, w, yc, h, pf, right=True):
    """reach bar with a pointed inner end; x0 = flank side"""
    s = 1 if right else -1; tip = min(0.07, w * 0.6)
    bg.add_patch(Polygon([(x0, yc - h / 2), (x0 + s * (w - tip), yc - h / 2), (x0 + s * w, yc), (x0 + s * (w - tip), yc + h / 2), (x0, yc + h / 2)],
                         fc=LT[pf], ec=C[pf], lw=0.5, zorder=4))
for title, dark, tint, arrays in GROUPS:
    bg.add_patch(Rectangle((X0, y), XW, GH, fc=tint, ec="none", zorder=1)); bg.add_patch(Rectangle((X0, y), 0.055, GH + RH * len(arrays), fc=dark, ec="none", zorder=3))
    bg.text(XL, y + GH / 2 + 0.004, title, fontsize=6.6, fontweight="bold", color=dark, va="center", zorder=5)
    y += GH
    for k, a in enumerate(arrays):
        g = S[S.array_id == a].set_index("platform"); n = g.assembled_bp.iloc[0]
        if k: bg.plot([X0 + .055, X0 + XW], [y, y], color="#D9DDE1", lw=0.5, zorder=1)
        bg.text(XL, y + RH * 0.34, NAME[a], fontsize=6.8, fontweight="bold", va="center")
        bg.text(XL, y + RH * 0.72, f"{n / 1e3:,.0f} kb, {g.units.iloc[0]} unit{'s' if g.units.iloc[0] > 1 else ''}", fontsize=6.2, va="center", color=INK2)
        bg.add_patch(Rectangle((XT, y + 0.015), TW, RH - 0.03, fc=RD, ec="none", zorder=1.5))
        for side, xf in (("L", XT - FL), ("R", XT + TW)):
            lc = LC.get(a) == side
            bg.add_patch(Rectangle((xf, y + 0.015), FL, RH - 0.03, fc="white" if lc else "#EFEFEF", ec="#777777" if lc else "none", lw=0.0, hatch="//////" if lc else None, zorder=1.5))
        for j, pf in enumerate(PF):
            r = g.loc[pf]; yc = y + (RH - 3 * LH) / 2 + LH * (j + 0.5)
            if r.crossing_n:
                bg.add_patch(Rectangle((XT - FL * 0.8, yc - 0.036), TW + FL * 1.6, 0.072, fc=C[pf], ec="none", zorder=4))
            else:
                if r.distal_n: arrow(XT - FL * 0.8, FL * 0.8 + TW * r.reach_distal_bp / n, yc - 0.0185, 0.036, pf)
                if r.proximal_n: arrow(XT + TW + FL * 0.8, FL * 0.8 + TW * r.reach_proximal_bp / n, yc + 0.0185, 0.036, pf, False)
            for xx, v, big in zip(XN, (r.distal_n, r.crossing_n, r.proximal_n), (0, 1, 0)):
                bg.text(xx + 0.06, yc + 0.004, f"{v}" if v else "–", fontsize=6.0, va="center", ha="center", fontweight="bold" if big and v else "normal",
                        color=("black" if v else "#999999"), zorder=5)
            bg.text(XT - FL - 0.04, yc + 0.004, pf, fontsize=6.0, va="center", ha="right", zorder=5)
        y += RH

# ---------------------------------------------------------------- B molecules
YB = YA + HA + 0.08; HB = 1.75
card(X0, YB, XW, HB, "B", "Individual molecules and reads at three arrays")
EX = [(find("pat", "chr14"), 0.14, 1.70, 60, "Crossed by all three platforms"), (find("mat", "chr14"), 2.02, 1.70, 60, "No molecule shared with paternal chr14"),
      (find("mat", "chr21"), 3.90, 2.78, 110, "No molecule crosses; five overlapping Bionano molecules join the flanks")]
NMAX = 4; PW = 0.40            # PW: width of the platform names left of the bars
for a, xa, wa, pad, sub in EX:
    ax = axin(xa + PW, YB + 0.56, wa - PW, HB - 0.56 - 0.31)
    s, e = [int(v) for v in a.split("_")[-2:]]; L = (e - s) / 1e3
    ax.axvspan(0, L, color=RD, lw=0, zorder=0)
    yy = 0
    for pf in PF:
        y0 = yy
        g = M[(M.array_id == a) & (M.platform == pf)].copy()
        g["deep"] = g[["reach_distal_bp", "reach_proximal_bp"]].max(axis=1)
        if g.crossing.any():
            q = g[g.crossing].assign(w=lambda d: d.ref_end - d.ref_start).sort_values("w", ascending=False).head(NMAX); path = set()
        else:
            path = set(str(TL.loc[a, "strict_path_molecules"]).split(",")) if pf == "Bionano" and TL.loc[a, "strict_path"] else set()
            q = g[g.molecule.astype(str).isin(path)].sort_values("ref_start") if path else pd.concat(
                [g[g.distal].nlargest(2, "reach_distal_bp"), g[g.proximal].nlargest(2, "reach_proximal_bp")])
            if path:     # internal molecules of the path are not flank anchored, take them from the placements
                pl = pd.read_csv(T / "rdna_tiling_placements.tsv", sep="\t"); pl = pl[(pl.array_id == a) & pl.molecule_id.astype(str).isin(path)]
                q = pl.sort_values("ref_start").assign(crossing=False)
                assert len(q) == len(path), (len(q), path)
        for r in q.itertuples():
            x0, x1 = max((r.ref_start - s) / 1e3, -pad), min((r.ref_end - s) / 1e3, L + pad)
            ax.add_patch(Rectangle((x0, yy + 0.18), x1 - x0, 0.64, fc=C[pf] if r.crossing or path else LT[pf], ec=C[pf], lw=0.4, zorder=3)); yy += 1
        ax.annotate(pf, (0, (y0 + yy) / 2), xycoords=("axes fraction", "data"), xytext=(-3, 0), textcoords="offset points", fontsize=6.0, va="center", ha="right")
        yy += 0.55
    ax.set(xlim=(-pad, L + pad), ylim=(yy - 0.3, -0.3), yticks=[])
    for v in (0, L): ax.axvline(v, color="#A8608A", lw=0.6, ls=(0, (3, 2)), zorder=4)
    ax.tick_params(axis="x", labelsize=6, length=2, pad=1.5); ax.spines[["left", "right", "top"]].set_visible(False)
    ax.set_xlabel("Distance from distal array boundary (kb)", fontsize=6, labelpad=1)
    bg.text(xa, YB + 0.335, f"{NAME[a]}, {L:,.0f} kb", fontsize=6.6, fontweight="bold", va="center"); bg.text(xa, YB + 0.465, sub, fontsize=6, va="center", color=INK2)

# ---------------------------------------------------------------- C assembled vs measured length
YC = YB + HB + 0.08; HC = HH - YC - 0.05; WC = 4.25
card(X0, YC, WC, HC, "C", "Does the measured length match the assembled length?")
bg.add_patch(Rectangle((0.16, YC + 0.30), 0.22, 0.085, fc="#DDB9CF", ec="none")); bg.text(0.43, YC + 0.345, "assembled length", fontsize=6.2, va="center")
bg.text(1.40, YC + 0.345, "measured:", fontsize=6.2, va="center")
for p, xx in zip(PF, (1.93, 2.42, 2.89)):
    bg.plot([xx], [YC + 0.342], "o", ms=3.6, color=C[p], mec="white", mew=0.3); bg.text(xx + 0.06, YC + 0.345, p, fontsize=6.2, va="center")
bg.text(3.22, YC + 0.345, "(dot = one molecule)", fontsize=6.2, va="center", color=INK2)
order = GROUPS[0][3] + GROUPS[1][3]
AY, AH = YC + 0.58, HC - 0.58 - 0.30
ax = axin(1.36, AY, 1.72, AH)
CX = (3.38, 3.90)
for xx, t in zip(CX, ("assembled", "measured")): bg.text(xx, AY - 0.06, t, fontsize=5.8, va="center", ha="center", color=INK2)
for i, a in enumerate(order):
    n = S[S.array_id == a].assembled_bp.iloc[0] / 1e3
    ax.barh(i, n, height=0.74, color="#DDB9CF", lw=0, zorder=1)
    allv = []
    for j, pf in enumerate(PF):
        v = M[(M.array_id == a) & (M.platform == pf)].measured_len_bp.dropna() / 1e3; allv += list(v)
        ax.scatter(v, [i + (j - 1) * 0.23] * len(v), s=11, color=C[pf], ec="white", lw=0.3, zorder=3)
    ty = AY + AH * (i + 0.5) / len(order); lo, hi = min(allv), max(allv)
    ok = a != order[-1]
    bg.text(CX[0], ty, f"{n:.0f} kb", fontsize=6.2, va="center", ha="center")
    bg.text(CX[1], ty, f"{lo:.0f}–{hi:.0f} kb" if len(allv) > 1 else f"{lo:.0f} kb", fontsize=6.2, va="center", ha="center", fontweight="normal" if ok else "bold", color="black" if ok else GROUPS[1][1])
ax.set(xlim=(0, 335), ylim=(len(order) - 0.5, -0.5), yticks=range(6)); ax.set_yticklabels([NAME[a] for a in order], fontsize=6.2)
ax.tick_params(axis="x", labelsize=6, length=2, pad=1.5); ax.tick_params(axis="y", length=0, pad=2)
ax.set_xlabel("Array length (kb)", fontsize=6, labelpad=1); ax.spines[["right", "top"]].set_visible(False)

# ---------------------------------------------------------------- D copy number
XD = X0 + WC + 0.08; WD = X0 + XW - XD
card(XD, YC, WD, HC, "D", "Are all rDNA copies assembled?")
ax = axin(XD + 0.62, YC + 0.30, WD - 0.62 - 0.14, HC - 0.30 - 0.30)
tot = int(S.drop_duplicates("array_id").units.sum()); assert tot == 111
ax.barh(0, 410, height=0.56, fc="white", ec="#777777", lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.barh(0, tot, height=0.56, color="black", lw=0, zorder=2)
ax.text(tot / 2, 0, f"{tot}", fontsize=6.6, va="center", ha="center", color="white", fontweight="bold", zorder=3)
ax.text((tot + 410) / 2, 0, "~300 more in reads", fontsize=6, va="center", ha="center", color="black", zorder=3)
for i, v in ((1, 410), (2, 441)):
    ax.barh(i, v, height=0.56, color="#B9C0C6", lw=0); ax.text(tot / 2, i, f"{v}", fontsize=6.6, va="center", ha="center", fontweight="bold")
ax.plot((346.1, 499.9), [2, 2], color="black", lw=0.8); [ax.plot([c, c], [1.88, 2.12], color="black", lw=0.8) for c in (346.1, 499.9)]
ax.set(xlim=(0, 515), ylim=(2.5, -0.5), yticks=range(3)); ax.set_yticklabels(["In the\nassembly", "In ONT\nreads", "In Illumina\nreads"], fontsize=6.2, linespacing=0.9)
ax.tick_params(axis="x", labelsize=6, length=2, pad=1.5); ax.tick_params(axis="y", length=0, pad=2)
ax.set_xlabel("45S copies per diploid genome", fontsize=6, labelpad=1); ax.spines[["right", "top"]].set_visible(False)
out = A / "results/figures/FigureS8"
for ext in ("pdf", "svg", "png", "tiff"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext in ("png", "tiff") else None, **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}))
fig.savefig("/path/to/tmp/s8.png", dpi=190)
print(W, HH, YC, HC)
