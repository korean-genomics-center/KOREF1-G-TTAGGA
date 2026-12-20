#!/usr/bin/env python3
"""Circular map of the KOREF1 mitochondrial genome. From outside: genes (heavy-strand-coded outside, light-strand-coded inside), variants against rCRS, HiFi depth, GC content.
Inputs: results/ of 02_variants.py. Output: results/Figure_mtDNA.{png,pdf}, copy at $FIGURE_COPY."""
import os, re
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Wedge
A = Path(__file__).resolve().parent.parent; O = A / "results"; K = "".join(l.strip() for l in open(A / "work/mt.fa") if l[0] != ">").upper(); L = len(K)
G = pd.read_csv(O / "genes.tsv", sep="\t"); V = pd.read_csv(O / "variants_vs_rCRS.tsv", sep="\t"); D = pd.read_csv(O / "depth_alleles_hifi.tsv", sep="\t"); hap = open(O / "haplogrep3.txt").read().split("\n")[1].split("\t"); found = hap[6].strip('"').split()
mpl.rcParams.update({"font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "text.color": "#1F2328"}); INK2 = "#5A6270"
FW, FH = 7.1, 5.55; fig = plt.figure(figsize=(FW, FH)); R = 1.34; ax = fig.add_axes([0, 0, FH / FW, 1]); ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.axis("off")
deg = lambda p: 90 - 360 * p / L; xy = lambda p, r: (r * np.cos(np.radians(deg(p))), r * np.sin(np.radians(deg(p))))
def arc(a, b, r, w, **k): ax.add_patch(Wedge((0, 0), r, deg(b), deg(a), width=w, **k))
def rad(p, r, t, **k):      # text along the radius, readable on both sides
    a = deg(p) % 360; f = 90 < a < 270; x, y = xy(p, r); ax.text(x, y, t, rotation=a + 180 if f else a, rotation_mode="anchor", ha="right" if f else "left", va="center", **k)
def tan(p, r, t, **k): a = (deg(p) - 90) % 360; a = a - 180 if 90 < a < 270 else a; x, y = xy(p, r); ax.text(x, y, t, rotation=a, ha="center", va="center", **k)
CX = {"ND": ("#2F6DB5", "Complex I (ND)"), "CYB": ("#7A5BA6", "Complex III (CYB)"), "CO": ("#2E8B6F", "Complex IV (CO)"), "ATP": ("#E0902B", "Complex V (ATP)"), "RNR": ("#8C939D", "rRNA"), "T": ("#C8392F", "tRNA"), "D": ("#DDE1E6", "Control region")}
AA = dict(zip("TF TV TL1 TI TQ TM TW TA TN TC TY TS1 TD TK TG TR TH TS2 TL2 TE TT TP".split(), "F V L I Q M W A N C Y S D K G R H S L E T P".split()))
# genes
TQ = {}
for s in "+-":      # tRNA letters at least 2 degrees apart
    t = [[x.gene, (x.start + x.end) / 2] for x in G[(G.type == "tRNA") & (G.strand == s)].itertuples()]
    for _ in range(300):
        for a, b in zip(t, t[1:]):
            if b[1] - a[1] < 92: k = (92 - b[1] + a[1]) / 2; a[1] -= k; b[1] += k
    TQ |= {a: b for a, b in t}
ro, w = 1.10, .075; arc(0, L, ro, 2 * w + .006, fc="#F5F6F8", ec="none"); dl = int(G[G.gene == "MT-TP"].end.iloc[0]); arc(dl, L, ro, 2 * w + .006, fc=CX["D"][0], ec="none"); tan((dl + L) / 2, ro - w, "Control region", fontsize=6)
for _, g in G.iterrows():
    n = g.gene[3:]; k = next(x for x in ("ND", "CYB", "CO", "ATP", "RNR", "T") if n.startswith(x)); up = g.strand == "+"; r = ro if up else ro - w - .006; arc(g.start - 1, g.end, r, w, fc=CX[k][0], ec="white", lw=.4, zorder=3 + (n == "ATP8")); m = (g.start + g.end) / 2
    if k == "T": x, y = xy(TQ[g.gene], ro + .03 if up else ro - 2 * w - .032); ax.text(x, y, AA[n], ha="center", va="center", fontsize=5.6, color=CX["T"][0], fontweight="bold")
    elif n == "ATP8": tan(m, ro - 1.5 * w - .006, n, fontsize=5.6, color=CX[k][0], fontweight="bold", style="italic", zorder=6)
    elif n in ("ND3", "ND4L"): tan(m, r - w / 2, n, fontsize=5.1, color="white", fontweight="bold", style="italic", zorder=6)
    elif g.end - g.start > 640: tan(m, r - w / 2, {"RNR1": "12S rRNA", "RNR2": "16S rRNA"}.get(n, n), fontsize=6.4, color="white", fontweight="bold", style="normal" if k == "RNR" else "italic", zorder=6)
    else: rad(m, ro + .022, n, fontsize=6.2, color=CX[k][0], fontweight="bold", style="italic") if n not in ("ND6",) else tan(m, r - w / 2, n, fontsize=6, color="white", fontweight="bold", style="italic", zorder=6)
ax.add_patch(Wedge((0, 0), ro + .06, 0, 360, width=.0025, fc="#30363D", lw=0)); [ax.plot(*zip(xy(p, ro + .06), xy(p, ro + .078)), color="#30363D", lw=.6) for p in range(0, L, 1000)]
for p in range(0, L, 1000):
    if p % 2000 == 0: x, y = xy(p, ro + .1); ax.text(x, y + (.02 if abs(x) < .4 and y > 0 else -.02 if abs(x) < .4 else 0), f"{p // 1000} kb" if p else "1", ha="center" if abs(x) < .4 else "left" if x > 0 else "right", va="center", fontsize=6, color=INK2)
# variants against rCRS
VC = {"missense": "#C8392F", "synonymous": "#2F6DB5", "RNA gene": "#5A6270", "control region": "#E0902B"}; rv = .875
def kind(v): return "missense" if "p." in v.effect else "synonymous" if "syn" in v.effect else "control region" if v.gene == "non-coding" else "RNA gene"
V["kind"] = V.apply(kind, axis=1); lab = []
for _, v in V.iterrows(): e = re.search(r"p\.(\w+)", v.effect); s = f"{v.rCRS_pos:g}" + (v.KOREF1 if v.rCRS == "-" else "del" if v.KOREF1 == "-" else f"{v.rCRS}>{v.KOREF1}"); lab.append(s + (f" ({e[1]})" if e else ""))
V["lab"] = lab; V = V.sort_values("KOREF1_pos").reset_index(drop=True); pos = V.KOREF1_pos.to_numpy(float); sp = L / 360 * 3.35; q = pos.copy()
for _ in range(4000):      # spread the labels
    moved = False
    for i in range(len(q)):
        j = (i + 1) % len(q); gap = q[j] - q[i] if j else q[0] + L - q[-1]
        if gap < sp - 1: s = (sp - gap) / 2; q[i] -= s; q[j] += s; moved = True
    if not moved: break
ax.add_patch(Wedge((0, 0), rv + .012, 0, 360, width=.003, fc="#B4BAC3", lw=0)); V.rCRS_pos = V.rCRS_pos.astype(float)
for i, v in V.iterrows():
    c = VC[v.kind]; ax.plot(*xy(v.KOREF1_pos, rv + .01), "o", ms=3.4, color=c, mec="white", mew=.3, zorder=5); (x1, y1), (x2, y2) = xy(v.KOREF1_pos, rv - .01), xy(q[i], rv - .06); ax.plot([x1, x2], [y1, y2], color=c, lw=.45)
    a = deg(q[i]) % 360; f = 90 < a < 270; x, y = xy(q[i], rv - .066); ax.text(x, y, v["lab"], rotation=a + 180 if f else a, rotation_mode="anchor", ha="left" if f else "right", va="center", fontsize=4.9, color=c)
# HiFi depth, heteroplasmy
r0, h = .4, .105; dm = D.depth.max(); p = np.arange(0, L, 25); dv = np.array([D.depth[i:i + 25].mean() for i in p]); t = np.radians(deg(p + 12.5)); t = np.r_[t, t[0] - 2 * np.pi]; rr = r0 + h * np.r_[dv, dv[0]] / dm
ax.fill(np.r_[rr * np.cos(t), (r0 * np.cos(t))[::-1]], np.r_[rr * np.sin(t), (r0 * np.sin(t))[::-1]], color="#9CC3B5", lw=0); ax.add_patch(Wedge((0, 0), r0, 0, 360, width=.002, fc="#30363D", lw=0))
H = D[D.minor_fraction >= .05]; print("heteroplasmy", H.to_string()); 
for _, z in H.iterrows(): ax.plot(*xy(z.pos, r0 + h / 2), marker="D", ms=4, color="#1F2328", mec="white", mew=.4, zorder=7); ax.text(*xy(z.pos + 420, r0 + h / 2), f"{100 * z.minor_fraction:.0f}% C", fontsize=5.4, ha="center", va="center", rotation=(deg(z.pos + 420) - 90), fontweight="bold", zorder=7)
# GC content, 200-bp windows
g0 = .32; KK = K + K; gc = np.array([sum(KK[(i - 100) % L:(i - 100) % L + 200].count(b) for b in "GC") / 200 for i in p]); m = sum(K.count(b) for b in "GC") / L; rg = g0 + .05 * (np.r_[gc, gc[0]] - m) / np.abs(gc - m).max(); tg = np.r_[np.radians(deg(p)), np.radians(deg(0)) - 2 * np.pi]
for s, c in ((1, "#4C566A"), (-1, "#B8BFCA")): rs = np.where(s * (rg - g0) > 0, rg, g0); ax.fill(np.r_[rs * np.cos(tg), (g0 * np.cos(tg))[::-1]], np.r_[rs * np.sin(tg), (g0 * np.sin(tg))[::-1]], color=c, lw=0)
ax.text(0, .075, "KOREF1 mtDNA", ha="center", fontsize=9, fontweight="bold"); ax.text(0, -.005, f"{L:,} bp, circular", ha="center", fontsize=7); ax.text(0, -.085, f"haplogroup {hap[1].strip(chr(34))}", ha="center", fontsize=7.6, fontweight="bold", color="#C8392F")
# panel at the right
X = FH / FW + .005; n = G.type.value_counts()
def block(y, t, hs, dy=.0): fig.text(X, y, t, fontsize=7.2, fontweight="bold"); fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(X - .012, y - .003), frameon=False, fontsize=6.3, handlelength=1.1, handleheight=.8, labelspacing=.28, borderpad=.2)
block(.955, f"Genes ({len(G)})", [Patch(fc=c, label=l) for c, l in CX.values()]); fig.text(X, .775, "Outer ring, heavy-strand genes;\ninner ring, light-strand genes.\nLetters: amino acid of the tRNA", fontsize=5.8, color=INK2, va="top", linespacing=1.2)
kc = V.kind.value_counts(); block(.67, f"Variants vs. rCRS ({len(V)})", [Line2D([], [], marker="o", ls="", ms=4, color=c, label=f"{k[0].upper() + k[1:]} ({kc[k]})") for k, c in VC.items()]); fig.text(X, .565, "Labels: rCRS positions", fontsize=5.8, color=INK2, va="top", linespacing=1.2)
block(.46, "Read support", [Patch(fc="#9CC3B5", label=f"HiFi depth (median {int(D.depth.median()):,}×)"), Line2D([], [], marker="D", ls="", ms=4, color="#1F2328", label="Second allele in ≥5% of reads")]); block(.365, f"GC content (mean {100 * m:.1f}%)", [Patch(fc="#4C566A", label="Above the mean"), Patch(fc="#B8BFCA", label="Below the mean")])
PO = dict(l.split("\t") for l in open(O / "read_classes.tsv").read().split("\n")[:-1]); mat, pat, unc = int(PO["m"]), int(PO.get("p", 0)), int(PO["0"]) + int(PO["a"]); tot = mat + pat + unc
fig.text(X, .27, "Parental origin of the reads", fontsize=7.2, fontweight="bold"); bx = fig.add_axes([X, .232, .19, .022]); bx.barh(0, mat, color="#2F6DB5"); bx.barh(0, pat, left=mat, color="#C8392F"); bx.barh(0, unc, left=mat + pat, color="#C9CED6"); bx.axis("off"); bx.set_xlim(0, tot)
for k, (t, v, c) in enumerate((("Maternal", mat, "#2F6DB5"), ("Paternal", pat, "#C8392F"), ("Unclassified", unc, INK2))): fig.text(X, .205 - .023 * k, f"{t} {v:,}", fontsize=6.4, fontweight="bold" if k < 2 else "normal", color=c)
print(dict(n), dict(kc), len(found))
for o in [O / "Figure_mtDNA"] + ([Path(os.environ["FIGURE_COPY"])] if os.environ.get("FIGURE_COPY") else []):
    for e in ("png", "pdf"): fig.savefig(f"{o}.{e}", dpi=400, facecolor="white")
