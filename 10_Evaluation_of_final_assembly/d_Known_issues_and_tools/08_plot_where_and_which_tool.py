"""Main Figure 3 of the submission, merged with the known-issues map and the per-tool summaries.
A: both haplotypes, sequence classes and the known-issues track (157 loci called by >= 2 tools, 3 low-confidence intervals, 47 stretches without k-mer support); inset: share of assembly and track by location; B: per tool, class of the flagged bases, total, and share inside the concordant sequence.
Usage: 08_plot_where_and_which_tool.py flagged_by_class.tsv tool_agreement.txt errset_dir output_prefix"""
import importlib, os, sys, re, tempfile
from pathlib import Path
sys.dont_write_bytecode = True; sys.path.insert(0, str(Path(__file__).resolve().parent)); A = importlib.import_module("01_annotate_nucflag")
import matplotlib as mpl; mpl.use("Agg"); import matplotlib.pyplot as plt, pandas as pd
from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon
from matplotlib.lines import Line2D
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": "#1F2328"}); INK, INK2, GREEN = "#1F2328", "#5A6270", "#0B8A6A"
T0 = pd.read_csv(sys.argv[1], sep="\t").set_index("tool"); CONF = {m[1].strip(): float(m[2]) for m in (re.match(r"(.+?)\s+[\d.]+ Mb\s+confirmed\s+([\d.]+)%", l) for l in open(sys.argv[2])) if m}
C = [("Unique sequence", "#E3E6EA", "Other"), ("Segmental duplication", "#E8C15A", "SD"), ("Satellite", "#5B8DB8", "CenSat"), ("Low-confidence interval", "#8E6BB0", "LowConf"), ("rDNA", "#C8392F", "rDNA")]; COL = {k: c for _, c, k in C}
FH = 7.35; fig = plt.figure(figsize=(7.1, FH)); CH = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
def head(y, l, t): fig.text(.005, 1 - y / FH, l, fontsize=10, fontweight="bold", va="center"); fig.text(.035, 1 - y / FH, t, fontsize=8.5, fontweight="bold", va="center")
# ---- A
reg = pd.read_csv(sys.argv[3] + "/fig2_error_regions.tsv", sep="\t"); assert len(reg) == 157
KI = Path(__file__).resolve().parents[2] / "40_KnownIssues_Landscape/results"; km = {h: [(q[0], (int(q[1]) + int(q[2])) / 2) for q in (l.rstrip("\n").split("\t") for l in open(KI / f"known_issues_v5.base_level.hap{h}.bed") if l[0] != "#") if q[5] == "k-mer"] for h in (1, 2)}; assert len(km[1]) + len(km[2]) == 47
ov = pd.read_csv(KI / "overview.tsv", sep="\t").set_index("feature"); lo = ov[ov.index.str.startswith("loc:")]; ASM, TRK = lo.total_bp.sum(), lo.in_track_bp.sum(); print("track", TRK, ASM)
top = .42; HA = 3.75; ax = fig.add_axes([.01, 1 - (top + HA) / FH, .985, HA / FH]); W, G = .30, .06; MX = 256e6
ax.set_xlim(-.1, 24.05); ax.set_ylim(MX * 1.01, -22e6); ax.axis("off"); ann = {h: A.build_annotation(h) for h in (1, 2)}
def merge3(v, gap=3e6):
    out = []
    for m in sorted(v):
        if out and m - out[-1][-1] < gap: out[-1].append(m)
        else: out.append([m])
    return [sum(o) / len(o) for o in out]
for i, c in enumerate(CH):
    hs = [h for h in (1, 2) if c in ann[h]]; x0 = i + .5 - (W + G / 2 if len(hs) == 2 else W / 2); ax.text(i + .5, -13e6, c[3:], ha="center", va="center", fontweight="bold", fontsize=7)
    for j, h in enumerate(hs):
        x = x0 + j * (W + G); a = ann[h][c]; L = a["len"]; b = FancyBboxPatch((x, 0), W, L, boxstyle="round,pad=0,rounding_size=.1", mutation_aspect=3e7, fc=COL["Other"], ec="none", zorder=2); ax.add_patch(b)
        for k in ("SD", "CenSat", "LowConf", "rDNA"):
            for s, e in A.merge([(s - 150e3, e + 150e3) for s, e in a["cls"][k].iv if e - s >= (10e3 if k == "SD" else 5e3)]):
                r = Rectangle((x, s), W, max(e - s - 300e3, 4e5), fc=COL[k], lw=0, zorder=3); ax.add_patch(r); r.set_clip_path(b)
        ax.add_patch(FancyBboxPatch((x, 0), W, L, boxstyle="round,pad=0,rounding_size=.1", mutation_aspect=3e7, fc="none", ec="#8A919C", lw=.45, zorder=5)); sd = -1 if j == 0 else 1; ex = x if sd < 0 else x + W
        for m in merge3(((reg.start + reg.end) / 2)[(reg.hap == h) & (reg.chr == c)]): ax.add_patch(Polygon([(ex + sd * .01, m), (ex + sd * .15, m - 2.9e6), (ex + sd * .15, m + 2.9e6)], closed=True, fc=INK, lw=0, zorder=6))
        for m in merge3([m for q, m in km[h] if q == c]): ax.plot([x + W / 2], [m - 4.6e6 if m < 1e6 else m + 4.6e6 if m > L - 1e6 else m], marker="o", ms=2.6, mfc=GREEN, mec="white", mew=.3, zorder=7, clip_on=False)
        ax.text(x + W / 2, L + 12e6, "PM"[h - 1], ha="center", va="center", fontsize=5.5, color=INK2)
ax.plot([12.9, 12.9], [183e6, 233e6], color=INK2, lw=1.2); ax.text(12.78, 208e6, "50 Mb", ha="right", va="center", color=INK2, fontsize=6.5)
lg = ax.legend([Line2D([], [], marker=(3, 0, 30), ls="none", ms=5, mfc=INK, mec="none"), Line2D([], [], marker="o", ls="none", ms=4, mfc=GREEN, mec="none")], ["Error locus called by at least two tools (157)", "Sequence without k-mer support (47)"], loc="upper left", bbox_to_anchor=(.605, .515), frameon=False, fontsize=6.7, handletextpad=.3, labelspacing=.45)
# inset: where the track lies
gx = fig.add_axes([.625, 1 - (top + HA - .02) / FH, .325, 1.12 / FH]); gx.set_xlim(0, 100); gx.set_ylim(0, 100); gx.axis("off"); GL = [("loc:acrocentric short arm", "Acrocentric\nshort arms", "#1F2328"), ("loc:centromeric region", "Centromeric\nregions", "#7C8594"), ("loc:chromosome ends (100 kb)", "", "#B4BAC3"), ("loc:arms", "Chromosome\narms", "#E3E6EA")]; pos = {}
for nm, col, y in (("Assembly, 5,944 Mb", "total_bp", 62), ("Known issues, 16.5 Mb", "in_track_bp", 14)):
    x = 0; gx.text(0, y + 22, nm, fontweight="bold", va="bottom", fontsize=7)
    for k, t, c in GL:
        w = 100 * lo.loc[k, col] / lo[col].sum(); gx.add_patch(Rectangle((x, y), w, 19, fc=c, ec="white", lw=.5)); pos[k, col] = (x, w)
        if w > 5: gx.text(x + w / 2, y + 9.5, f"{w:.0f}%", ha="center", va="center", fontsize=6.6, fontweight="bold", color=INK if c == "#E3E6EA" else "white")
        x += w
gx.text(pos["loc:acrocentric short arm", "in_track_bp"][1] / 2, 9, "Acrocentric short arms", ha="center", va="top", fontsize=6.5); a, w = pos["loc:centromeric region", "in_track_bp"]; gx.text(a + w / 2 - 3, 9, "Centromeres", ha="center", va="top", fontsize=6.5); gx.text(101, 23.5, f'Arms\n{pos["loc:arms", "in_track_bp"][1]:.0f}%', ha="left", va="center", fontsize=6.5, linespacing=1); gx.text(54, 59, "Chromosome arms", ha="center", va="top", fontsize=6.5)
head(.1, "A", "Known issues cover 0.28% of the assembly, 96% of it on acrocentric short arms and at centromeres")
# ---- shared key
y = 1 - (top + HA + .2) / FH; fig.legend([Rectangle((0, 0), 1, 1, fc=c) for _, c, _ in C], [n for n, *_ in C], loc="center", bbox_to_anchor=(.5, y), ncol=5, frameon=False, handlelength=1, handleheight=.9, columnspacing=1.6, handletextpad=.4, fontsize=7)
# ---- B
T = [("Flagger", "HiFi", "Flagger HiFi", "Regions of low HiFi depth"), ("Flagger", "ONT", "Flagger ONT", "Satellite arrays"), ("NucFlag", "HiFi", "NucFlag HiFi", "All repeat classes"), ("NucFlag", "ONT", "NucFlag ONT", "Compressed rDNA arrays"), ("GCI", "HiFi + ONT", "GCI", "No uniquely placed reads"), ("CRAQ", "All reads", "CRAQ", "Clipped reads at few sites")]
t2 = top + HA + .42; head(t2 + .1, "B", "Each tool flags a different kind of sequence, so a locus required at least two tools")
Y = [1.0, 2.15, 2.95, 4.0, 4.8, 5.85, 6.9]; H = .62; bx = fig.add_axes([.165, .02 / FH, .40, (FH - t2 - .68) / FH]); bx.set_xlim(0, 100); bx.set_ylim(7.6, .9); bx.axis("off"); X1, X2, X3 = 111, 124, 168
def bar(r, y):
    x = 0
    for _, c, k in C:
        w = 100 * r[k] / r.total; bx.add_patch(Rectangle((x, y), w, H, fc=c, ec="white", lw=.6))
        if w >= 7.5: bx.text(x + w / 2, y + H / 2, f"{w:.0f}%", ha="center", va="center", fontsize=6.3, color="white" if k in ("CenSat", "LowConf", "rDNA") else INK)
        x += w
bar(T0.loc["Assembly"], Y[0]); bx.text(-2, Y[0] + H / 2, "Whole genome", ha="right", va="center", fontweight="bold"); bx.text(X1, Y[0] + H / 2, "5,944", ha="center", va="center", color=INK2)
for (t, p, k, msg), y in zip(T, Y[1:]):
    r = T0.loc[k]; bar(r, y); bx.text(-2, y + H / 2, p, ha="right", va="center", color=INK2); bx.text(X1, y + H / 2, f"{r.total / 1e6:.1f}", ha="center", va="center"); v = CONF[k]
    bx.add_patch(Rectangle((X2, y + .1), 30, H - .2, fc="#ECEEF1", lw=0, clip_on=False)); bx.add_patch(Rectangle((X2, y + .1), .3 * v, H - .2, fc="#0B8A6A", lw=0, clip_on=False)); bx.text(X2 + 31.5, y + H / 2, f"{int(v + .5)}%", ha="left", va="center", fontweight="bold"); bx.text(X3, y + H / 2, msg, ha="left", va="center")
for t, y in (("Flagger", (Y[1] + Y[2]) / 2), ("NucFlag", (Y[3] + Y[4]) / 2), ("GCI", Y[5]), ("CRAQ", Y[6])): bx.text(-40, y + H / 2, t, ha="left", va="center", fontweight="bold", fontsize=8)
for y in (1.88, 3.78, 5.63, 6.68): bx.plot([-40, 207], [y, y], color="#C9CED6", lw=.6, clip_on=False)
for x, s, ha in ((50, "Where the flagged bases lie (bar = 100%)", "center"), (X1, "Flagged\n(Mb)", "center"), (X2, "In a locus called\nby ≥2 tools", "left"), (X3, "What the tool\nmainly shows", "left")): bx.text(x, .82, s, ha=ha, va="bottom", fontweight="bold", linespacing=1.05)
for e in ("png", "pdf"): fig.savefig(f"{sys.argv[4]}.{e}", dpi=300, facecolor="white")
