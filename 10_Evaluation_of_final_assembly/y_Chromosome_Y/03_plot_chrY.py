#!/usr/bin/env python3
"""Figure (working S2): the four T2T chromosome Y assemblies compared.
A  sequence classes up to the Yq12 heterochromatin, joined by ribbons of aligned sequence (forward grey, inverted orange)
B  length of the Yq12 heterochromatin   C  intact copies of the ampliconic genes
Inputs: work/*.paf (01), results/gene_loci.tsv (02), the sequence classes and lengths of the submitted figure.
Output: results/Figure_chrY_comparison.{png,pdf}, results/aligned_blocks.tsv, copy at $FIGURE_COPY.{png,pdf}
"""
import collections, itertools, os, re
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon, Rectangle
A = Path(__file__).resolve().parent.parent; W, O = A / "work", A / "results"; D = A.parent.parent / "manuscript/publication/Figures/Supplementary/_data/chrY_seqcls"
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial", "font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "axes.linewidth": .5, "text.color": "#1F2328"})
ROWS = [("KOREF1", "KOREF1"), ("T2T_Yao", "T2T-YAO"), ("CN1", "CN1"), ("CHM13", "CHM13\n(HG002 Y)")]; INV, FWD, GREY = "#E0762B", "#C9CED6", "#5A6270"
CL = [("PAR", "#9AA1AB", "Pseudoautosomal"), ("XTR", "#8E7CC3", "X-transposed"), ("X-DEG", "#A9CCE3", "X-degenerate"), ("AMPL", "#1F5F8B", "Ampliconic"), ("CEN", "#B5484A", "Centromere and satellite (DYZ3, DYZ17, DYZ19)"), ("OTHER", "#E3E5E8", "Other")]; COL = {k: c for k, c, _ in CL}
def cls(l):
    for k in ("PAR", "AMPL", "XTR", "X-DEG", "HET"):
        if l.startswith(k): return k
    return "CEN" if l in ("SAT", "CEN", "DYZ17", "DYZ19") else "OTHER"
seg = {s: [(int(f[1]), int(f[2]), cls(f[3])) for f in (l.split("\t") for l in (D / f"{s}.seqcls.bed").read_text().splitlines() if l.strip())] for s, _ in ROWS}
tot = {f[0]: int(f[1]) for f in (l.split("\t") for l in (D / "lengths.tsv").read_text().splitlines()[1:])}
het = {s: next((a, b) for a, b, c in seg[s] if c == "HET") for s in seg}

def blocks(t, q):
    """the set of alignments with the largest aligned length minus 0.4 x their overlaps on both chromosomes (palindrome arms align twice; two alignments of the same sequence, 60% overlap or more, exclude each other), split at indels of 10 kb or more"""
    P = []
    for l in open(W / f"{t}.{q}.paf"):
        f = l.split("\t"); n = int(f[10])
        if n > 50000: P.append((int(f[7]), int(f[8]), int(f[2]), int(f[3]), f[4], n, next(x for x in f if x.startswith("cg:Z:"))[5:].strip(), float(next(x for x in f if x.startswith("de:f:"))[5:])))
    ov = lambda a, b, i: max(0, min(a[i + 1], b[i + 1]) - max(a[i], b[i]))
    small = lambda a, b, i: min(a[i + 1] - a[i], b[i + 1] - b[i])
    pen = {(i, j): .4 * (ov(P[i], P[j], 0) + ov(P[i], P[j], 2)) if all(ov(P[i], P[j], k) < .6 * small(P[i], P[j], k) for k in (0, 2)) else 1e9 for i, j in itertools.combinations(range(len(P)), 2)}; best = (0, ())
    def go(i, pick, w):
        nonlocal best
        if w > best[0]: best = (w, tuple(pick))
        if i < len(P) and w + sum(p[5] for p in P[i:]) > best[0]:
            g = P[i][5] - sum(pen[j, i] for j in pick)
            if g > 0: go(i + 1, pick + [i], w + g)
            go(i + 1, pick, w)
    go(0, [], 0); out = []; mm = al = 0
    for i in best[1]:
        ts, te, qs, qe, st, _, cg, de = P[i]; a = b = 0; t0, q0 = 0, 0
        def put(a, b):
            if a - t0 > 5000: out.append((ts + t0, ts + a, *((qs + q0, qs + b) if st == "+" else (qe - b, qe - q0)), st))
        for n, c in re.findall(r"(\d+)([=XID])", cg):
            n = int(n)
            if c in "ID" and n >= 10000: put(a, b); a += n * (c == "D"); b += n * (c == "I"); t0, q0 = a, b; continue
            if c in "=X": al += n; mm += n * (c == "X")
            a += n * (c != "I"); b += n * (c != "D")
        put(a, b)
    return out, al, mm

fig = plt.figure(figsize=(7.1, 3.2)); H = .56; B0 = .245
ax = fig.add_axes([.083, B0, .485, .625]); bx = fig.add_axes([.585, B0, .155, .625]); cx = fig.add_axes([.775, B0, .22, .625]); M = 1e6; h = .105
tsv = ["upper\tlower\tupper_start\tupper_end\tlower_start\tlower_end\tstrand"]
for i, (s, _) in enumerate(ROWS[:-1]):
    q = ROWS[i + 1][0]; bl, al, mm = blocks(s, q); cov = np.zeros(het[s][0] + 1, bool); [cov.__setitem__(slice(a, b), True) for a, b, *_ in bl]; print(f"{s} vs {q}: {100*cov.mean():.1f}% of {s} in aligned blocks, identity {100*(1-mm/al):.3f}%, inverted", [(f"{a/1e6:.2f}-{b/1e6:.2f}", f"{c/1e6:.2f}-{d/1e6:.2f}") for a, b, c, d, st in bl if st == "-"])
    for a, b, c, d, st in sorted(bl, key=lambda x: x[4] == "-"):
        tsv.append("\t".join(map(str, (s, q, a, b, c, d, st)))); x = [(a / M, i + h), (b / M, i + h)] + ([(d / M, i + 1 - h), (c / M, i + 1 - h)] if st == "+" else [(c / M, i + 1 - h), (d / M, i + 1 - h)])
        ax.add_patch(Polygon(x, closed=True, fc=FWD if st == "+" else INV, ec="none" if st == "+" else "#A9500F", lw=.4, alpha=.6 if st == "+" else .85, zorder=1 if st == "+" else 2))
(O / "aligned_blocks.tsv").write_text("\n".join(tsv) + "\n")
G = collections.defaultdict(list); N = collections.defaultdict(collections.Counter)
for f in (l.split("\t") for l in (O / "gene_loci.tsv").read_text().splitlines()[1:]):
    ok = f[8] == "intact" if f[1] != "DAZ" else float(f[6]) >= .75      # DAZ: the number of its internal repeats differs between copies, so loci are counted
    if ok: N[f[0]][f[1]] += 1; G[f[0], f[1]].append((int(f[2]), int(f[3])))
for i, (s, lab) in enumerate(ROWS):
    for a, b, c in seg[s]:
        if c != "HET" and a < het[s][0]: ax.add_patch(Rectangle((a / M, i - h), (b - a) / M, 2 * h, fc=COL[c], ec="none", zorder=3))
    ax.add_patch(Rectangle((0, i - h), het[s][0] / M, 2 * h, fill=False, ec="#30363D", lw=.4, zorder=4)); t = sorted(G[s, "TSPY"]); m = t[len(t) // 2][0]; t = [x for x in t if abs(x[0] - m) < 1.2e6]
    k = [t[len(t) // 2]];      # the array = neighbours less than 60 kb apart
    for x in t[len(t) // 2 + 1:]:
        if x[0] - k[-1][1] < 60000: k.append(x)
    for x in t[:len(t) // 2][::-1]:
        if k[0][0] - x[1] < 60000: k.insert(0, x)
    print(s, "TSPY array", k[0][0], k[-1][1], len(k), "copies", dict(N[s])); ax.add_patch(Rectangle((k[0][0] / M, i - h), (k[-1][1] - k[0][0]) / M, 2 * h, fc="#F2C230", ec="none", zorder=5))
    ax.text(-.5, i, lab, ha="right", va="center", fontsize=7, fontweight="bold" if i == 0 else "normal", linespacing=1.05); L = (het[s][1] - het[s][0]) / M
    bx.barh(i, L, height=2 * h * 1.9, color="#C8392F" if i == 0 else "#A9AFB8"); bx.text(L + .8, i, f"{L:.1f}", va="center", fontsize=6.5, fontweight="bold" if i == 0 else "normal"); print(s, "total", tot[s], "Yq12", round(L, 2), "proximal", het[s][0])
ax.text(1.35, .5, "0.59 Mb of PAR1\nmissing in KOREF1", fontsize=5.4, va="center", linespacing=1.05, color="#8A2A20"); ax.annotate("", (.95, .55), (1.3, .5), arrowprops=dict(arrowstyle="-", lw=.5, color="#8A2A20"))
ax.text(23.75, 2.5, "b2/b3\ninversion", fontsize=5.6, ha="right", va="center", linespacing=1.05, color="#A9500F", fontweight="bold")
ax.set_xlim(0, 28); bx.set_xlim(0, 46); ax.set_xlabel("Position on chromosome Y (Mb)", labelpad=2); bx.set_xlabel("Length (Mb)", labelpad=2); bx.set_xticks([0, 20, 40])
for a in (ax, bx): a.set_ylim(3.4, -.35); a.set_yticks([]); [a.spines[k].set_visible(False) for k in ("top", "right", "left")]; a.tick_params(length=2, width=.5)
bx.spines["left"].set_visible(True)
F = ["TSPY", "RBMY", "DAZ", "CDY", "BPY2", "HSFY", "VCY"]; cx.set_xlim(-.5, len(F) - .5); cx.set_ylim(3.4, -.35); cx.axis("off"); mx = {f: max(N[s][f] for s, _ in ROWS) for f in F}; cm = mpl.colormaps["Blues"]
for j, f in enumerate(F):
    cx.text(j, -.37, f, ha="center", va="bottom", fontsize=5.1, fontstyle="italic"); same = len({N[s][f] for s, _ in ROWS}) == 1
    for i, (s, _) in enumerate(ROWS):
        v = N[s][f]; c = "#F1F2F4" if same else cm(.15 + .6 * (v / mx[f] - .6) / .4); cx.add_patch(Rectangle((j - .47, i - .3), .94, .6, fc=c, ec="none"))
        cx.text(j, i, str(v), ha="center", va="center", fontsize=7 if not same else 6.5, fontweight="normal" if same else "bold", color=GREY if same else ("white" if sum(mpl.colors.to_rgb(c)) < 1.5 else "#1F2328"))
for x, l, t in ((.004, "A", "Sequence up to Yq12: same order, four inversions"), (.578, "B", "Yq12 heterochromatin"), (.765, "C", "Ampliconic gene copies")): fig.text(x, .955, l, fontsize=9.5, fontweight="bold", va="center"); fig.text(x + .023, .955, t, fontsize=7.2, fontweight="bold", va="center")
hd = [Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, c, _ in CL] + [Rectangle((0, 0), 1, 1, fc=c, ec="none") for c in ("#F2C230", FWD, INV)]
fig.legend(hd, [n for *_, n in CL] + [r"$\it{TSPY}$ array", "Aligned, same orientation", "Aligned, inverted"], loc="lower left", bbox_to_anchor=(.07, -.005), ncol=4, frameon=False, fontsize=6, handlelength=1.1, handleheight=.8, columnspacing=1.2, labelspacing=.35)
for o in [O / "Figure_chrY_comparison"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else []):
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=600, facecolor="white")
