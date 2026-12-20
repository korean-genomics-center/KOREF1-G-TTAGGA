"""Figure 3: restoration of the paternal chr13p and maternal chr15q ends. A, reads recovered by template; B, chr13p; C, chr15q; D, phase of the restored chr15q end in ONT reads."""
import re, bisect, collections, csv, subprocess
import numpy as np, matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from pathlib import Path
D = Path(__file__).resolve().parent.parent; X = D / "work"; E = D.parents[1] / "supplementary_tables"
ST = "/path/to/conda/envs/ribotin/bin/samtools"
PAT, MAT, INK, INK2, GREY, GRID = "#C8392F", "#2F6DB5", "#1F2328", "#5A6270", "#B4BAC3", "#E3E6EA"; L1, L2, NEW = "#6FA58A", "#A9CDBA", "#E4F0E9"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": .6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
                     "text.color": INK, "axes.labelcolor": INK, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
hm = collections.defaultdict(list)
for h in ("pat", "mat"):
    for l in open(X / f"st/{h}.bed"): f = l.split("\t"); hm[f[0], h].append(int(f[1]))
T = {r[0]: r[1:] for r in csv.reader(open(D / "results/Supplementary_Table_12a.tsv"), delimiter="\t")}; row = lambda s: next(v for k, v in T.items() if k.startswith(s))
FH = 7.7; fig = plt.figure(figsize=(7.1, FH)); LX, WX = .175, .80
def axes(top, h, x=LX, w=WX): return fig.add_axes([x, 1 - (top + h) / FH, w, h / FH])      # top and height in inches
def head(top, l, t): fig.text(.01, 1 - top / FH, l, fontsize=10, fontweight="bold", va="center"); fig.text(.04, 1 - top / FH, t, fontsize=8, fontweight="bold", va="center")
def bare(ax): ax.spines[["top", "right", "left", "bottom"]].set_visible(False); ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
def box(ax, a, b, y, c, t="", **k): ax.add_patch(Rectangle((a, y), b - a, .6, fc=c, ec="none")); ax.text((a + b) / 2, y + .3, t, ha="center", va="center", fontsize=6.5, **k)
def name(ax, y, t): ax.text(-.012, y, t, transform=ax.get_yaxis_transform(), ha="right", va="center")
def hapm(ax, key, shift, xlim, bw, ylim, ticks):
    b = np.arange(xlim[0], xlim[1] + bw, bw)
    for h, c, s in (("pat", PAT, 1), ("mat", MAT, -1)): v = np.histogram((np.array(hm[key, h]) + shift) / 1e6, b)[0]; ax.bar(b[:-1], s * v, bw * .9, align="edge", color=c, lw=0, zorder=3)
    ax.axhline(0, color=INK2, lw=.5, zorder=4); ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_yticks(ticks); ax.spines[["top", "right", "bottom"]].set_visible(False); ax.tick_params(bottom=False, labelbottom=False); ax.yaxis.set_major_formatter(lambda v, _: f"{abs(v):,.0f}")
def xaxis(ax, t): ax.spines["bottom"].set_visible(True); ax.tick_params(bottom=True, labelbottom=True); ax.set_xlabel(t, labelpad=2)
ct = lambda k, a, b: sum(a <= x < b for x in hm[k])
# A: reads recovered by template
head(.1, "A", "The other KOREF1 haplotype recovers more reads than T2T-CHM13"); ax = axes(.28, .72, w=.62); c13, k1 = row("HiFi reads of the matching parent in the terminal 1 Mb, T2T"), row("HiFi reads of the matching parent in the terminal 1 Mb, opp")
for i, t in enumerate(("13p, paternal reads", "15q, maternal reads")):
    a, b = int(c13[i]), int(k1[i]); y = -i * 1.15; ax.barh(y + .2, a, .36, color=GREY); ax.barh(y - .2, b, .36, color=L1); ax.text(a + 35, y + .2, f"{a:,}", va="center", fontsize=6.5); ax.text(b + 35, y - .2, f"{b:,}", va="center", fontsize=6.5); ax.text(b + 290, y - .2, f"({b / a:.1f}×)", va="center", fontsize=7, fontweight="bold"); name(ax, y, t)
bare(ax); ax.axvline(0, color=INK2, lw=.6); ax.set_xlim(0, 3700); ax.set_ylim(-1.6, .5)
for k, (c, t) in enumerate(((GREY, "T2T-CHM13 as template"), (L1, "KOREF1 as template"))): y = 1 - (.42 + .16 * k) / FH; fig.patches.append(Rectangle((.79, y - .005), .012, .01, fc=c, ec="none", transform=fig.transFigure)); fig.text(.81, y, t, va="center", fontsize=6.5)
fig.text(LX, 1 - 1.07 / FH, "HiFi reads in the terminal 1 Mb", fontsize=6.5, color=INK2, va="center")
# B: chr13p
head(1.36, "B", "13p: 2.79 Mb restored, reported as a low-confidence interval"); xl = (0, 3.2); ax = axes(1.5, .62); bare(ax); ax.set_xlim(*xl); ax.set_ylim(.1, 2.9)
box(ax, 2.791608, xl[1], 2.2, GREY); ax.annotate("", (0, 2.5), (2.791608, 2.5), arrowprops=dict(arrowstyle="<->", color=INK2, lw=.6, shrinkA=0, shrinkB=0)); ax.text(1.395, 2.5, "missing (2.79 Mb)", ha="center", va="center", fontsize=6.5, color=INK2, bbox=dict(fc="white", ec="none", pad=1.5))
seg = [(0, .466851), (.466851, 1.738906), (1.738906, 2.603480), (2.603480, 2.731736), (2.731736, 2.739779), (2.739779, 2.776066), (2.776066, 2.791608)]
for i, (a, b) in enumerate(seg): box(ax, a, b, 1.25, L1 if i % 2 == 0 else L2, f"{b - a:.2f} Mb" if i < 3 else "")
box(ax, 2.588786, 2.9086, .3, INK2); name(ax, 2.5, "Draft assembly"); name(ax, 1.55, "Local contigs"); name(ax, .6, "rDNA array")
for j, (key, top, t) in enumerate((("00_gapclosed|13p", 2.25, "Hap-mers when\nassembled"), ("9_final|13p", 2.89, "Hap-mers in the\nfinal assembly"))):
    ax = axes(top, .56); hapm(ax, key, 0, xl, .05, (-520, 230), [-400, 0, 200]); p, m = (ct((key, h), 0, 2588786) for h in ("pat", "mat")); ax.axvspan(2.4, 2.6, color="#F4EFDF", lw=0, zorder=0); fig.text(.012, 1 - (top + .28) / FH, t, va="center")
    ax.text(.02, -330, f"{100 * p / (p + m):.1f}% paternal", fontsize=8, fontweight="bold", va="center"); ax.text(.52, -330, f"({p:,} paternal, {m:,} maternal, up to the rDNA array)", fontsize=6.5, va="center", color=INK2); print(key, p, m)
    if j: ax.text(2.43, -365, "maternal hap-mers entered\nduring polishing", ha="right", va="center", fontsize=6.5, color=INK); xaxis(ax, "Position on paternal chromosome 13 (Mb)")
for k, (c, t) in enumerate(((PAT, "paternal hap-mer"), (MAT, "maternal hap-mer"))): x = .715 + .135 * k; y = 1 - 1.36 / FH; fig.patches.append(Rectangle((x, y - .005), .012, .01, fc=c, ec="none", transform=fig.transFigure)); fig.text(x + .017, y, t, va="center", fontsize=6.5)
# C: chr15q
head(4.0, "C", "15q: 96 kb restored; the local contig overlaps the draft by 925 kb at 99.996% identity"); xb = (95.64, 96.72); J = 96.614605; EN = 96.710948; ax = axes(4.14, .42); bare(ax); ax.set_xlim(*xb); ax.set_ylim(1.15, 2.9)
box(ax, xb[0], J, 2.2, GREY); ax.text((J + EN) / 2, 2.5, "missing", ha="center", va="center", fontsize=6.5, color=INK2); box(ax, 95.689234, J, 1.25, L2, "overlap, 925 kb"); box(ax, J, EN, 1.25, L1, "96 kb added"); name(ax, 2.5, "Draft assembly"); name(ax, 1.55, "Local contig")
p, m = (ct(("9_final|15q", h), 1100000 - 1021714, 1100000) for h in ("pat", "mat")); print("15q", p, m); ax3 = axes(4.68, .52); hapm(ax3, "9_final|15q", 96710948 - 1100000, xb, .02, (-1000, 200), [-800, 0]); fig.text(.012, 1 - 4.94 / FH, "Hap-mers in the\nfinal assembly", va="center")
ax3.text(96.33, -520, f"{100 * m / (p + m):.1f}% maternal", fontsize=8, fontweight="bold", va="center"); ax3.text(96.33, -790, f"({m:,} maternal, {p:,} paternal)", fontsize=6.5, va="center", color=INK2); xaxis(ax3, "Position on maternal chromosome 15 (Mb)")
# D: ONT reads across the join. Reads are assigned to a parent with the SNVs before the join and tested at the SNVs after it
f = open(X / "hap15/mp.paf").read().split("\n")[0].split("\t"); cs = [x for x in f if x.startswith("cs:Z:")][0][5:]; q = int(f[2]); snv = {}
for op, v in re.findall(r"([:*+\-])([0-9a-z]+)", cs):
    if op == ":": q += int(v)
    elif op == "*": snv[q] = (v[1].upper(), v[0].upper()); q += 1
    elif op == "+": q += len(v)
keys = sorted(snv); old = [k for k in keys if k < 110000]      # SNVs inside the tandem repeat next to the join are not used
new = [k for k in keys if 117000 < k < 202000]; it = sorted(old + new); R = []
for l in subprocess.run([ST, "view", "-F", "0x904", str(X / "hap15/link.ont.bam")], capture_output=True, text=True).stdout.splitlines():
    c = l.split("\t"); p = int(c[3]) - 1; i = 0; d = {}
    for n, o in re.findall(r"(\d+)([MIDNSHP=X])", c[5]):
        n = int(n)
        if o in "M=X":
            for k in it[bisect.bisect_left(it, p):bisect.bisect_left(it, p + n)]: b = c[9][i + k - p]; d[k] = "m" if b == snv[k][0] else "p" if b == snv[k][1] else "x"
            p += n; i += n
        elif o in "IS": i += n
        elif o in "DN": p += n
    v = [d[k] for k in old if k in d]; a, b = v.count("m"), v.count("p"); h = "M" if a >= 3 and a >= 5 * b else "P" if b >= 3 and b >= 5 * a else None
    if h and any(k in d for k in new): R.append((h, d))
N = {h: sum(r[0] == h for r in R) for h in "MP"}; print("phasing SNVs", len(old), "reads", N)
head(5.7, "D", "15q: reads that cross the join show that the added end is maternal"); xd = (96.5, 96.716); ax = axes(6.1, 1.2); ax.set_xlim(*xd); ax.set_ylim(-14, 114); ax.axvspan(J, EN, color=NEW, lw=0, zorder=0); ax.spines[["top", "right"]].set_visible(False)
ax.set_xticks([96.5, 96.55, 96.6, 96.65, 96.7]); ax.set_yticks([0, 50, 100]); ax.yaxis.grid(True, color=GRID, lw=.6); ax.set_axisbelow(True); ax.axvline(J, color=INK, lw=.8, ls=(0, (3, 2)), zorder=2); ax.set_xlabel("Position on maternal chromosome 15 (Mb)", labelpad=2)
for h, c, mk in (("M", MAT, "D"), ("P", PAT, "o")):
    n = [sum(k in r[1] for r in R if r[0] == h) for k in it]; y = [100 * sum(r[1].get(k) == "m" for r in R if r[0] == h) / t for k, t in zip(it, n)]; x = [96.5 + k / 1e6 for k in it]; print(h, [(round(a, 4), round(b, 1), t) for a, b, t in zip(x, y, n)])
    ax.plot(x, y, color=c, lw=1.8, marker=mk, ms=4.6, mec="white", mew=.7, zorder=3)
    for a, b, t, k in zip(x, y, n, it):
        if k in new: ax.text(a, b + (-11 if h == "M" else 11), f"{t}", ha="center", va="center", fontsize=6.5, color=INK2)
ax.text(96.5412, 84, f"Maternal reads (n = {N['M']})", ha="center", va="center", fontweight="bold"); ax.text(96.5412, 16, f"Paternal reads (n = {N['P']})", ha="center", va="center", fontweight="bold")
fig.text(.012, 1 - 6.7 / FH, "Reads that match\nthe maternal\nassembly (%)", va="center"); ax.text((xd[0] + J) / 2, 121, "draft: SNVs used to assign reads to a parent", ha="center", va="bottom", fontsize=6.5, color=INK2); ax.text((J + EN) / 2, 121, "added 96 kb: test of the same reads", ha="center", va="bottom", fontsize=6.5, color=INK); ax.text(J + .0015, 50, "join", fontsize=6.5, va="center")
for s in ("png", "pdf"):
    for o in (D / "results/FigureS21_new", E / "FigureS21_new"): fig.savefig(f"{o}.{s}", dpi=600, facecolor="white")
