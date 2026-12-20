#!/usr/bin/env python3
"""Figure 19 (article numbering): where the 31-mers without read support lie, and their effect on QV.
A location along each chromosome; B the chromosome ends with >= 300 such 31-mers within 3 kb, and read depth near the ends;
C sequence context; D QV with and without the outermost 3 kb. Replaces the earlier layout of this figure (2026-12-17).
usage: 06_plot_qv_ends_message.py <out prefix>"""
import csv, sys, collections
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
O = Path(__file__).resolve().parent.parent; A = O.parent
FAI = "/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta.fai"
B = str(A / "28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.{}_only.bed")
PAT, MAT = "#C8392F", "#2F6DB5"; INK, INK2, GREY, LG = "#1F2328", "#5A6270", "#B4BAC3", "#E9ECF0"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.linewidth": .6, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
rd = lambda p: list(csv.DictReader(open(O / "results" / p), delimiter="\t"))
HAP = {"hap1": ("Paternal", PAT), "hap2": ("Maternal", MAT)}; END = 3000
fig = plt.figure(figsize=(7.2, 8.0)); lab = lambda x, y, s: fig.text(x, y, s, fontsize=10, fontweight="bold", va="top")
# ---- A location along each chromosome: chromosome ends (outermost 3 kb) and 1-Mb bins elsewhere with >= 10 unsupported 31-mers
ax = fig.add_axes([.075, .555, .40, .385]); OUT = []; PK = {}; SZ = lambda n: np.asarray(n) * .045
ORD = [f"chr{i}" for i in range(1, 23)] + ["chrXY"]
for h in ("hap1", "hap2"):
    L = {l.split()[0]: int(l.split()[1]) for l in open(FAI % h)}
    PP = [(c, int(s), int(e)) for c, s, e, *_ in (l.split() for l in open(B.format(h)))]; PK[h] = (PP, L)
    EN, IB = collections.Counter(), collections.Counter()
    for c, a0, b0 in PP:
        if min(a0, L[c] - b0) < END: EN[c, 0 if a0 < L[c] / 2 else L[c]] += 1
        else: IB[c, a0 // 1_000_000] += 1
    nm, col = HAP[h]; off = -.19 if h == "hap1" else .19
    row = lambda c: ORD.index(c if c in ORD else "chrXY") + off
    for c, n in L.items(): ax.plot([0, n / 1e6], [row(c)] * 2, color=LG, lw=2.2, solid_capstyle="butt", zorder=1)
    X = [(p / 1e6, row(c), n) for (c, p), n in EN.items()] + [((b0 + .5), row(c), n) for (c, b0), n in IB.items() if n >= 10]
    ax.scatter([x for x, _, _ in X], [y for _, y, _ in X], s=SZ([n for _, _, n in X]), color=col, alpha=.8, lw=.4, ec="white", zorder=3)
    OUT.append(("A", h, "ends", sum(EN.values()), "interior bins>=10", sum(n for n in IB.values() if n >= 10), "of", sum(IB.values())))
for h, c, p, t, ha in (("hap1", "chr4", 203, "153.87 Mb\n186.48 Mb", "left"), ("hap1", "chr19", 56.87, "56.87 Mb", "left"), ("hap2", "chr19", 59.94, "59.94 Mb", "left"), ("hap1", "chr12", 0, "8–9 kb", "left")):
    y = ORD.index(c) + (-.19 if h == "hap1" else .19); ax.text(p + (-4 if ha == "right" else 5), y + (.17 if c == "chr4" else -.12 if h == "hap1" else .12), t, linespacing=1.0, fontsize=5.4, color=HAP[h][1], ha=ha, va="center", zorder=4)
ax.set_yticks(range(len(ORD)), [c[3:] if c != "chrXY" else "X / Y" for c in ORD], fontsize=5.8); ax.tick_params(axis="y", length=0); ax.set_ylim(len(ORD) - .4, -.7)
ax.set_xlim(-6, 255); ax.set_xlabel("Position (Mb)"); ax.spines["left"].set_visible(False)
ax.legend(handles=[ax.scatter([], [], s=SZ(v), color=INK2, alpha=.8, lw=0) for v in (100, 500, 2000)] + [Line2D([], [], marker="o", ls="", color=PAT, ms=4), Line2D([], [], marker="o", ls="", color=MAT, ms=4)],
          labels=["100", "500", "2,000", "Paternal (upper)", "Maternal (lower)"], title="31-mers without read support", title_fontsize=6, alignment="left", frameon=False, fontsize=5.8, loc="lower right", bbox_to_anchor=(1.0, .02), labelspacing=1.0, borderpad=0)
# ---- B chromosome ends with >= 300 unsupported 31-mers within 3 kb: counts per 250 bp over the outermost 6 kb
nb = 24; EB = collections.defaultdict(lambda: np.zeros(nb)); ET = collections.Counter()
for h in ("hap1", "hap2"):
    PP, L = PK[h]
    for c, a0, b0 in PP:
        dd = min(a0, L[c] - b0); arm = "p" if a0 < L[c] / 2 else "q"
        if dd < 6000: EB[h, c, arm][int(dd // 250)] += 1
        if dd < END: ET[h, c, arm] += 1
key = lambda k: (k[0], int(k[1][3:]) if k[1][3:].isdigit() else 30 if k[1] == "chrX" else 31, k[2])
ROWS = sorted([k for k, v in ET.items() if v >= 300], key=key); OUT.append(("B rows", len(ROWS), sum(ET[k] for k in ROWS), sum(ET.values())))
yy = [i + .6 * (k[0] == "hap2") for i, k in enumerate(ROWS)]; ny = yy[-1] + 1
ax = fig.add_axes([.585, .675, .315, .265]); from matplotlib.colors import PowerNorm
for y, k in zip(yy, ROWS): ax.imshow(EB[k][None, :], extent=(0, 6, y + .45, y - .45), aspect="auto", cmap="Greys", norm=PowerNorm(.5, 0, 700), interpolation="nearest")
ax.axvline(3, color=INK2, lw=.6, ls=":"); ax.set_xlim(0, 6); ax.set_ylim(ny - .4, -.6); ax.set_xticks([]); ax.tick_params(axis="y", length=0)
ax.set_yticks(yy, [f"{k[1][3:]}{k[2]}" for k in ROWS], fontsize=5.6)
for t, k in zip(ax.get_yticklabels(), ROWS): t.set_color(HAP[k[0]][1])
for sp in ("left", "bottom"): ax.spines[sp].set_visible(False)
for h in ("hap1", "hap2"):
    ys = [y for y, k in zip(yy, ROWS) if k[0] == h]; ax.text(-.24, (ys[0] + ys[-1]) / 2, HAP[h][0], transform=ax.get_yaxis_transform(), rotation=90, color=HAP[h][1], fontweight="bold", fontsize=6.8, va="center", ha="center")
bx = fig.add_axes([.905, .675, .075, .265]); bx.barh(yy, [ET[k] for k in ROWS], .7, color=[HAP[k[0]][1] for k in ROWS]); bx.set_ylim(ny - .4, -.6); bx.set_yticks([]); bx.spines["left"].set_visible(False)
bx.set_xlim(0, 2300); bx.set_xticks([0, 1000, 2000], ["0", "1,000", "2,000"], fontsize=5.3); bx.set_xlabel("Within 3 kb", fontsize=5.8, labelpad=1)
cax = fig.add_axes([.585, .955, .12, .008]); cb = fig.colorbar(plt.cm.ScalarMappable(PowerNorm(.5, 0, 700), "Greys"), cax=cax, orientation="horizontal"); cb.set_ticks([0, 100, 400, 700]); cb.ax.tick_params(labelsize=5.2, length=1.5, pad=1); cb.outline.set_linewidth(.4)
fig.text(.71, .959, "31-mers without read support per 250 bp", fontsize=5.6, va="center")
ax2 = fig.add_axes([.585, .555, .315, .1]); ax2.axvline(3, color=INK2, lw=.6, ls=":")
ends = [l.split() for l in open(O / "work/ends6k.bed")]
for p, c, n in (("hifi", INK, "HiFi"), ("ont", "#8A6FC0", "ONT")):
    base = float(open(O / f"work/{p}.baseline").read()); dep = collections.defaultdict(dict)
    for l in open(O / f"work/{p}.ends6k.depth"):
        a, b, v = l.split(); dep[a][int(b) - 1] = int(v)
    Y = []
    for a, s, e in ends:
        s, e = int(s), int(e); v = np.array([dep[a].get(i, 0) for i in (range(0, 6000) if s == 0 else range(e - 1, e - 6001, -1))], float); Y.append(v.reshape(60, 100).mean(1) / base)
    Y = np.array(Y); med = np.median(Y, 0); xx = np.arange(60) * .1 + .05; ax2.plot(xx, med, color=c, lw=1.4); ax2.fill_between(xx, *np.percentile(Y, (25, 75), 0), color=c, alpha=.15, lw=0)
    OUT.append((p, "median relative depth at 0.05, 1, 3, 5.95 kb", [round(med[i], 2) for i in (0, 10, 30, 59)]))
    ax2.text(5.95, .25 if p == "hifi" else .9, n, color=c, ha="right", va="center", fontsize=6.5, fontweight="bold")
ax2.set_xlim(0, 6); ax2.set_ylim(0, 1.0); ax2.set_xlabel("Distance from the chromosome end (kb)"); ax2.set_ylabel("Read depth\n(× genome)", fontsize=6.3)
# ---- C counts by place and sequence context
CX = collections.defaultdict(dict); IN = collections.defaultdict(dict)
for r in rd("qv_end_context.tsv"): CX[r["hap"]][r["context"]] = int(r["n_31mers"])
for r in rd("qv_interior_context.tsv"): IN[r["hap"]][r["context"]] = int(r["n_31mers"])
cat = [("TTAGGG repeat", "#1b8f66", "TTAGGG repeat"), ("G-rich degenerate repeat", "#B8860B", "G-rich degenerate repeat"), ("GTT-rich degenerate repeat", "#4a3aa7", "GTT-rich degenerate repeat"),
       ("GA/CT-rich (>=80%)", "#B5477E", "GA/CT-rich repeat"), ("GC-rich (>=65%)", "#6C7A89", "GC-rich sequence"), ("other", GREY, "Other")]
CI = {q[0]: q for q in cat}
ax = fig.add_axes([.165, .255, .80, .175]); rows = [("hap1", CX, "Within 3 kb of an end"), ("hap1", IN, "Rest of the chromosomes"), ("hap2", CX, "Within 3 kb of an end"), ("hap2", IN, "Rest of the chromosomes")]
yt = []
for i, (h, src, nm) in enumerate(rows):
    y = i + .5 * (i > 1); l = 0; tot = sum(src[h].values())
    for q in cat:
        v = src[h].get(q[0], 0)
        if not v: continue
        ax.barh(y, v, .72, left=l, color=q[1], ec="white", lw=.8)
        if v >= 900: ax.text(l + v / 2, y, f"{v:,}", ha="center", va="center", color="white" if q[0] != "other" else INK, fontsize=6.2)
        l += v
    ax.text(l + 150, y, f"{tot:,}", va="center", fontsize=7, fontweight="bold"); yt.append((y, nm))
    OUT.append((h, nm, tot))
for h, y in (("hap1", .5), ("hap2", 3.0)): ax.text(-.205, y, HAP[h][0], transform=ax.get_yaxis_transform(), color=HAP[h][1], fontweight="bold", fontsize=7.2, va="center", ha="left")
ax.set_yticks([a for a, _ in yt], [b for _, b in yt], fontsize=6.6); ax.tick_params(axis="y", length=0); ax.set_ylim(3.9, -.55); ax.set_xlim(0, 13800)
ax.xaxis.set_major_formatter(lambda v, _: f"{int(v):,}"); ax.set_xlabel("31-mers without read support")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=q[1]) for q in cat], labels=[q[2] for q in cat], frameon=False, fontsize=6.3, ncol=6, loc="lower left", bbox_to_anchor=(-.01, 1.0), handlelength=1, columnspacing=1.3)
# ---- D QV with and without the outermost 3 kb
Q = {(r["hap"], r["k"]): r for r in rd("qv_with_without.tsv")}
ax = fig.add_axes([.165, .05, .80, .125]); y = 0; yt = []
for k in ("31", "21"):
    for h in ("hap1", "hap2"):
        r = Q[h, k]; a, b = float(r["QV_all"]), float(r["QV_without_3kb_ends"]); nm, col = HAP[h]
        ax.annotate("", (b - .25, y), (a + .25, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3, alpha=.55, mutation_scale=8), zorder=1)
        ax.plot(a, y, "o", ms=6, mfc="white", mec=col, mew=1.4, zorder=2); ax.plot(b, y, "o", ms=6, color=col, zorder=2)
        ax.text(a - .3, y, f"{a:.1f}", ha="right", va="center", fontsize=6.5); ax.text(b + .3, y, f"{b:.1f}", ha="left", va="center", fontsize=6.8, fontweight="bold")
        yt.append((y, f"{nm}, k = {k}")); y += 1
    y += .4
ax.set_yticks([a for a, _ in yt], [b for _, b in yt], fontsize=6.6); ax.tick_params(axis="y", length=0); ax.set_ylim(y - .8, -.6); ax.set_xlim(64, 84)
ax.set_xlabel("Consensus quality value (Merqury QV, hybrid Illumina and HiFi k-mers)")
ax.legend([Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, mew=1.3, ms=5.5), Line2D([], [], marker="o", ls="", color=INK2, ms=5.5)], ["Whole assembly (reported)", "Without the outermost 3 kb of each end"],
          frameon=False, fontsize=6.3, loc="lower left", bbox_to_anchor=(-.01, .98), ncol=2, columnspacing=2)
for q, w, s, t in ((.005, .985, "A", "Location along each chromosome"), (.51, .985, "B", "Chromosome ends, outermost 6 kb"), (.005, .485, "C", "Sequence context"), (.005, .222, "D", "QV with and without the outermost 3 kb")):
    lab(q, w, s); fig.text(q + .03, w - .004, t, fontsize=7.5, fontweight="bold", va="top")
for e, dpi in (("png", 400), ("pdf", None)): fig.savefig(f"{sys.argv[1]}.{e}", dpi=dpi)
for x in OUT: print(*x)
