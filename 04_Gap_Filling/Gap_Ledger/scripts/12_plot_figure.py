#!/usr/bin/env python3
"""12_plot_figure.py - figure of gap closing and polishing (Figure 4 of the article).

A  ideogram of the final assembly (paternal and maternal copy of each chromosome) with the position of every gap of
   the scaffold that entered gap closing, coloured by the strategy that closed it; satellite arrays (CenSat) and rDNA
   arrays are drawn as bands. The key lists the gaps closed and the sequence added by each strategy.
B  consensus quality (Merqury QV, k = 31) of both haplotypes after every polishing step.
C  sequence class of the corrected positions, by type of correction, compared with the genome (analysis 31, script 08).
Inputs : results/gap_ledger.tsv, results/summary_by_round.tsv (10_build_ledger.py), final-assembly .fai and
         AlphaAnnotation cenSat BED (read only, paths as in 10_build_ledger.py); table of the polishing steps
         ($POLISHING_TABLE; default: results/Supplementary_Table_11.tsv of analysis 31, the source of Table 3 of the article)
Outputs: results/Figure_gap_closing_polishing.{png,pdf}; a copy at $FIGURE_COPY.{png,pdf} if that is set
"""
import csv, os
from collections import Counter, defaultdict
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
KA = f"{R}/Results/KOREF_Assembly"
L = Path(__file__).resolve().parents[1]
OUT = [L / "results/Figure_gap_closing_polishing"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else [])      # FIGURE_COPY: optional second output (path without extension)
P = "FinalASM.KOREF_S1.Trio_Specific"
INK, INK2, GRID = "#1F2328", "#5A6270", "#E3E6EA"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": .6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK, "text.color": INK, "axes.labelcolor": INK})
# strategy classes of 10_build_ledger.py, in the order they were applied (Okabe-Ito colours)
STRAT = [("terminal end restored by local assembly", "Chromosome end, local assembly", "R1–R2", "#009E73"),
         ("unplaced scaffold", "Unplaced scaffolds", "R3", "#E69F00"),
         ("binned HiFi re-assembly (hifiasm)", "Parent-binned HiFi, hifiasm", "R4–R5", "#0072B2"),
         ("binned HiFi re-assembly (Flye)", "Parent-binned HiFi, Flye", "R6–R7", "#56B4E9"),
         ("contig chaining", "Contig chaining", "R8–R9", "#D55E00")]
COL = {s: c for s, _, _, c in STRAT}
CTX = [("rDNA", "rDNA"), ("CenSat", "Satellite"), ("SD", "SD"), ("TeloSubtelo", "Subtelo-\nmere"), ("OtherRepeat", "Other\nrepeat"), ("Unique", "Unique")]

rows = list(csv.DictReader(open(L / "results/gap_ledger.tsv"), delimiter="\t"))
assert len(rows) == 46 and {r["strategy_class"] for r in rows} <= set(COL) and {r["context_class"] for r in rows} <= {k for k, _ in CTX}, "unexpected ledger"
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
length, bands = {}, defaultdict(list)
for hap in ("hap1", "hap2"):
    for l in open(f"{KA}/Final_Assembly/{P}.{hap}.Reordered.fasta.fai"):
        c, n = l.split("\t")[:2]; length[hap, c] = int(n)
    for l in open(f"{KA}/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/{hap.capitalize()}/{P}.{hap}.Reordered.fasta.rm.cenSat.bed"):
        if l.startswith(("track", "#")): continue
        f = l.split("\t"); bands[hap, f[0]].append((int(f[1]), int(f[2]), "rDNA" if f[3].startswith("rDNA") else "sat"))
def base(seq): return seq.split("_Hap")[0]

FH = 8.45; fig = plt.figure(figsize=(7.1, FH))
def head(top, l, t, x=.01): fig.text(x, 1 - top / FH, l, fontsize=10, fontweight="bold", va="center"); fig.text(x + .03, 1 - top / FH, t, fontsize=8, fontweight="bold", va="center")
def axes(top, h, x, w): return fig.add_axes([x, 1 - (top + h) / FH, w, h / FH])

# A: ideogram
nf = sum(float(r["filled_len_final"]) > 0 for r in rows)
nsat = sum(r["context_class"] in ("CenSat", "rDNA") for r in rows)
head(.12, "A", f"Gap closing: {nsat} of the {len(rows)} gaps lay in or next to satellite or rDNA arrays")
ax = axes(.42, 3.55, .055, .935); ax.set_xlim(-.6, len(CH) - .4); ax.set_ylim(262, -12); ax.axis("off")
W, D = .27, .17
for i, c in enumerate(CH):
    for hap, dx in (("hap1", -D), ("hap2", D)):
        if (hap, c) not in length: continue
        if c in ("chrX", "chrY"): dx = 0
        x = i + dx; n = length[hap, c] / 1e6
        ax.add_patch(FancyBboxPatch((x - W / 2, 0), W, n, boxstyle="round,pad=0,rounding_size=0.12", mutation_aspect=8, fc="#F4F5F7", ec="#9AA1AB", lw=.5, zorder=1))
        for s, e, k in bands[hap, c]:
            ax.add_patch(Rectangle((x - W / 2 + .02, s / 1e6), W - .04, max((e - s) / 1e6, .25), fc="#3B4048" if k == "rDNA" else "#C3B8D6", lw=0, zorder=2))
    ax.text(i, -7, c[3:], ha="center", va="bottom", fontsize=7)
    for hap, dx, t in (("hap1", -D, "P"), ("hap2", D, "M")):
        if (hap, c) in length: ax.text(i + (0 if c in ("chrX", "chrY") else dx), 255, t, ha="center", va="top", fontsize=5.5, color=INK2)
for r in rows:
    hap = r["haplotype"]; c = base(r["final_seq"]); i = CH.index(c); s = int(r["final_start"]) / 1e6; n = float(r["filled_len_final"]) / 1e6
    x = i - D - W / 2 - .13 if hap == "hap1" else i + D + W / 2 + .13
    if c in ("chrX", "chrY"): x = i - W / 2 - .13 if hap == "hap1" else i + W / 2 + .13
    col = COL[r["strategy_class"]]; filled = n > 0
    ax.plot(x, s + n / 2, marker=">" if hap == "hap1" else "<", ms=5.2, mfc=col if filled else "white", mec=col, mew=.9, zorder=4, clip_on=False)
# key with the numbers of each strategy, in the empty lower right of the ideogram (data coordinates: chromosome index, Mb)
n_ = Counter(r["strategy_class"] for r in rows); mb_ = defaultdict(float)
for r in rows: mb_[r["strategy_class"]] += float(r["filled_len_final"]) / 1e6
kx, ky, cg, cm = 12.2, 165, 19.75, 21.5
ax.text(kx, ky - 12, "Strategy that closed the gap (rounds)", fontsize=6.8, fontweight="bold", va="center")
ax.text(cg, ky - 12, "Gaps", fontsize=6.8, fontweight="bold", va="center", ha="right"); ax.text(cm, ky - 12, "Mb added", fontsize=6.8, fontweight="bold", va="center", ha="right")
for k, (s_, name, rd_, col) in enumerate(STRAT):
    y = ky + k * 9; ax.plot(kx + .15, y, marker=">", ms=5.2, mfc=col, mec=col, clip_on=False); ax.text(kx + .55, y, f"{name} ({rd_})", va="center", fontsize=6.5)
    ax.text(cg, y, n_[s_], va="center", ha="right", fontsize=6.5); ax.text(cm, y, f"{mb_[s_]:.2f}", va="center", ha="right", fontsize=6.5)
y = ky + 5 * 9; ax.plot([kx, cm], [y - 4.8] * 2, color=INK2, lw=.5)
ax.text(kx + .55, y, "All", va="center", fontsize=6.5, fontweight="bold"); ax.text(cg, y, len(rows), va="center", ha="right", fontsize=6.5, fontweight="bold"); ax.text(cm, y, f"{sum(mb_.values()):.2f}", va="center", ha="right", fontsize=6.5, fontweight="bold")
y += 11; ax.plot(kx + .15, y, marker=">", ms=5.2, mfc="white", mec=INK2, mew=.9); ax.text(kx + .55, y, f"Open: contig ends joined, no new sequence ({len(rows) - nf} gaps)", va="center", fontsize=6.5)
y += 10
for dx, fc, t in ((0, "#C3B8D6", "Satellite array"), (3.2, "#3B4048", "rDNA array")):
    ax.add_patch(Rectangle((kx + .03 + dx, y - 2.2), .25, 4.4, fc=fc, ec="none")); ax.text(kx + .55 + dx, y, t, va="center", fontsize=6.5)
ax.text(kx + 6.0, y, "P, paternal; M, maternal", va="center", fontsize=6.5, color=INK2)
ax.plot([23, 23], [75, 125], color=INK2, lw=.8); ax.text(23, 129, "50 Mb", ha="center", va="top", fontsize=6.5, color=INK2)

# B: consensus quality after every polishing step
PAT, MAT, SAND = "#C8392F", "#2F6DB5", "#F4EFDF"
T = [r for r in csv.reader(open(os.environ.get("POLISHING_TABLE", L.parent / "31_Polishing_EditCounts/results/Supplementary_Table_11.tsv")), delimiter="\t")]
h = next(i for i, r in enumerate(T) if r[0] == "Order"); H = {c: i for i, c in enumerate(T[h])}
step = {hp: sorted((r for r in T[h + 1:] if r and r[0].isdigit() and r[H["Haplotype"]] == hp), key=lambda r: int(r[0])) for hp in ("Paternal", "Maternal")}
n = len(step["Paternal"]); assert n == len(step["Maternal"]) == 14
kind = [r[H["Step"]] for r in step["Paternal"]]; rnd = [r[H["Round"]] for r in step["Paternal"]]; qv = {hp: [float(r[H["QV (k = 31)"]]) for r in v] for hp, v in step.items()}
gain = {hp: v[-1] - v[0] for hp, v in qv.items()}
head(4.3, "B", f"Polishing: consensus QV rose by {gain['Paternal']:.1f} (paternal) and {gain['Maternal']:.1f} (maternal)")
a = axes(4.68, 1.62, .075, .83); a.spines[["top", "right"]].set_visible(False); a.set_axisbelow(True); a.yaxis.grid(True, color=GRID, lw=.6)
a.set_xlim(-.55, n - .45); a.set_xticks(range(n), ["Before" if i == 0 else {"Str": "SV", "SNV": "SNV,\nindel", "Con": "Contig"}[k[:3]] for i, k in enumerate(kind)], fontsize=6.5); a.tick_params(axis="x", length=0, pad=3)
g = [i for i in range(n) if kind[i].startswith("Contig")]; a.axvspan(g[0] - .5, g[-1] + .5, color=SAND, lw=0, zorder=0)
for i in range(1, n):
    if rnd[i] != rnd[i - 1]: a.axvline(i - .5, color="#B4BAC3", lw=.5, zorder=1)
for hp, c, m, d in (("Paternal", PAT, "o", -1), ("Maternal", MAT, "D", 1)):
    y = qv[hp]; a.plot(range(n), y, color=c, lw=1.6, marker=m, ms=4.2, mec="white", mew=.7, zorder=3)
    a.text(n - 1 + .2, y[-1] + d * .3, f"{hp}\n{y[-1]:.2f}", fontsize=7, va="center", ha="left", linespacing=1, clip_on=False); a.text(-.1, y[0] + d * .42, f"{y[0]:.2f}", ha="center", va="center", fontsize=6.5)
a.set_ylim(62.3, 68.6); a.set_yticks(range(63, 69)); a.set_ylabel("Consensus QV (k = 31)")
for r in dict.fromkeys(rnd):
    k = [i for i in range(n) if rnd[i] == r]
    if r != "–": a.text(sum(k) / len(k), 68.7, f"Round {r}" if len(k) > 1 else f"R{r}", ha="center", va="bottom", fontsize=6.5, color=INK2)
a.text(sum(g) / len(g), 62.45, "Low-QV segments\nreplaced by contigs", ha="center", va="bottom", fontsize=6.5, color=INK2, bbox=dict(fc=SAND, ec="none", pad=.8), zorder=2)
# C: what was corrected
K = {r["class"]: r for r in csv.DictReader(open(L.parent / "31_Polishing_EditCounts/results/edits_by_class.tsv"), delimiter="\t")}
CL = [("homopolymer", "Homopolymer", "#0B6B52", "w"), ("short tandem repeat", "Short tandem repeat", "#4FB28F", "w"), ("rDNA or telomere", "rDNA or telomere", "#C8392F", "w"), ("satellite", "Satellite", "#5B8DB8", "w"), ("SD", "Segmental duplication", "#E8C15A", INK), ("interspersed repeat", "Interspersed repeat", "#C9CED6", INK), ("other", "Other sequence", "#E9ECF0", INK)]
tot = {k: sum(int(K[c][k]) for c, *_ in CL) for k in ("bp", "SNV", "indel", "SV")}; sh = lambda k, cs: 100 * sum(int(K[c][k]) for c in cs) / tot[k]; TR = ("homopolymer", "short tandem repeat")
head(6.86, "C", f'Corrected sites: homopolymers and short tandem repeats, {sh("bp", TR):.0f}% of the genome, received {sh("indel", TR):.0f}% of the indel corrections')
c_ = axes(7.06, 1.02, .155, .755); c_.set_xlim(0, 100); c_.set_ylim(4.15, -.1); c_.axis("off")
for i, (k, n_1, u) in enumerate((("bp", "Whole genome", "5,944 Mb"), ("indel", "Indels", ""), ("SNV", "SNVs", ""), ("SV", "SVs", ""))):
    x = 0; y = i + (.12 if i else 0); c_.text(-1.2, y + .36, n_1, ha="right", va="center", fontsize=7, fontweight="bold"); c_.text(101.2, y + .36, u or f"{tot[k]:,}", ha="left", va="center", fontsize=6.8)
    for q, _, fc, tc in CL:
        w = sh(k, (q,)); c_.add_patch(Rectangle((x, y), w, .72, fc=fc, ec="white", lw=.6))
        if w >= 3.2: c_.text(x + w / 2, y + .36, f"{w:.0f}%", ha="center", va="center", fontsize=6.3, color=tc if tc != "w" else "white")
        x += w
fig.legend([Rectangle((0, 0), 1, 1, fc=fc) for _, _, fc, _ in CL], [t for _, t, _, _ in CL], loc="lower center", bbox_to_anchor=(.5, .002), ncol=7, frameon=False, fontsize=6.3, handlelength=.9, handleheight=.9, handletextpad=.35, columnspacing=1.0, borderaxespad=0)
for o in OUT:
    o.parent.mkdir(parents=True, exist_ok=True)
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600 if e == "png" else None, facecolor="white")
print("gaps", len(rows), "with new sequence", nf, "satellite or rDNA", nsat, dict(n_), {k: round(v, 2) for k, v in mb_.items()}, "QV gain", gain, "written", *OUT)
