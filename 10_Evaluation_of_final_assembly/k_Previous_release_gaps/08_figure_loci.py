#!/usr/bin/env python3
"""
08_figure_loci.py — Figure 10: loci and sequence classes of the KOREF1-G-TTAGGA
sequence that had no aligned counterpart in KOREF-S1 v2.1, with the positions of the previous N-gaps.
Input : tables of 01, 06, 07, 07c. Output: results/figures/FigSx_filled_loci.{pdf,svg,tiff,png}
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
ASM = f"{ROOT}/Results/KOREF_Assembly"
P = "FinalASM.KOREF_S1.Trio_Specific"
sys.path.insert(0, f"{ROOT}/10_Shared/17_CodeLib/figure_style")
from grnar_style import apply_style, save_fig, COL, OKABE_ITO  # noqa: E402
apply_style()

CLASSES = ["CenSat", "rDNA", "AcroPArm", "SD", "TeloSubtelo", "Other"]
LABEL = {"rDNA": "rDNA", "CenSat": "Centromeric satellite", "AcroPArm": "Acrocentric short arm, non-satellite",
         "SD": "Segmental duplication", "TeloSubtelo": "Telomere / subtelomere", "Other": "Other sequence"}
COLOR = {"rDNA": OKABE_ITO["vermillion"], "CenSat": OKABE_ITO["blue"], "AcroPArm": OKABE_ITO["purple"],
         "SD": OKABE_ITO["orange"], "TeloSubtelo": OKABE_ITO["green"], "Other": "#3D3D3D"}
HAPS = [("hap1", "Paternal", [f"chr{i}" for i in range(1, 23)] + ["chrY"]),
        ("hap2", "Maternal", [f"chr{i}" for i in range(1, 23)] + ["chrX"])]
# gene shown -> must lie (>=50% of the gene body) in a region of 07's table; position is taken from that region
GENES = {"Paternal": [("chr1", "SRGAP2B"), ("chr1", "NOTCH2NLC"), ("chr5", "SMN1"), ("chr7", "RASA4"), ("chr8", "DEFB4B"),
                      ("chr15", "CHRFAM7A"), ("chr16", "SULT1A3"), ("chrY", "DAZ3")],
         "Maternal": [("chr1", "NOTCH2"), ("chr1", "NOTCH2NLC"), ("chr5", "NAIP"), ("chr7", "RASA4"), ("chr8", "DEFB4B"),
                      ("chr15", "CHRFAM7A"), ("chrX", "G6PD")]}
GLAB = {"DEFB4B": "DEFB cluster", "SMN1": "SMN1, NAIP", "NAIP": "NAIP, GTF2H2", "DAZ3": "DAZ3, DAZ4"}
MINW = 0.35  # Mb, minimum drawn width

R = pd.read_csv(f"{A}/results/tables/SuppTable_unaligned_regions_997.tsv", sep="\t")
N = pd.read_csv(f"{A}/results/tables/SuppTable_prev_Ngaps_filled.tsv", sep="\t")
chrT = pd.read_csv(f"{A}/results/tables/notal_chr_by_class_bp.tsv", sep="\t")

HD = pd.read_csv(f"{A}/results/tables/hdr_in_filled_by_class.tsv", sep="\t")
HC = "#A9D6F2"  # filled N-gap that SyRI reports as HDR

fig = plt.figure(figsize=(COL["double"], 8.9))
H = 0.22  # half height of a chromosome bar
axes = {}
for j, (hap, name, chroms) in enumerate(HAPS):
    x0 = 0.058 + j * 0.49
    ax = fig.add_axes([x0, 0.292, 0.315, 0.632])
    bx = fig.add_axes([x0 + 0.327, 0.292, 0.098, 0.632])
    axes[name] = ax
    fai = {l.split()[0]: int(l.split()[1]) for l in open(f"{ASM}/Final_Assembly/{P}.{hap}.Reordered.fasta.fai")}
    sat = [l.split("\t") for l in open(f"{ASM}/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/{hap.capitalize()}/{P}.{hap}.Reordered.fasta.rm.cenSat.bed") if not l.startswith("track")]
    pieces = pd.read_csv(f"{A}/results/beds/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.classified.bed", sep="\t", header=None, names=["c", "s", "e", "k", "n"])
    hb = pd.read_csv(f"{A}/results/beds/KOREF1_{hap}.HDR_in_filled_Ngaps.bed", sep="\t", header=None, names=["c", "s", "e"])
    hd = HD[HD.haplotype == name].set_index("chrom").total_bp / 1e6
    r_, n_ = R[R.haplotype == name], N[N.haplotype == name]
    tab = chrT[chrT.hap == hap].set_index("chrom")
    for y, c in enumerate(chroms):
        ax.add_patch(Rectangle((0, y - H), fai[c] / 1e6, 2 * H, fc="#EDEDED", ec="none"))
        ax.add_collection(PatchCollection([Rectangle((int(p[1]) / 1e6, y - H), (int(p[2]) - int(p[1])) / 1e6, 2 * H)
                                           for p in sat if p[0] == c], fc="#BDBDBD", ec="none"))
        ax.add_collection(PatchCollection([Rectangle((a / 1e6, y - H), (b - a) / 1e6, 2 * H) for a, b in hb[hb.c == c][["s", "e"]].values], fc=HC, ec="none"))
        rc = r_[r_.chrom == c]
        big = rc[rc.length_bp >= MINW * 1e6]
        pc = pieces[pieces.c == c]
        for k in CLASSES:
            sel = [Rectangle((s / 1e6, y - H), (e - s) / 1e6, 2 * H) for s, e in pc[pc.k == k][["s", "e"]].values
                   if ((big.start <= s) & (big.end >= e)).any()]
            ax.add_collection(PatchCollection(sel, fc=COLOR[k], ec="none"))
        for s, e, k in rc[rc.length_bp < MINW * 1e6][["start", "end", "main_class"]].values:
            ax.add_patch(Rectangle(((s + e) / 2e6 - MINW / 2, y - H), MINW, 2 * H, fc=COLOR[k], ec="none"))
        ax.add_patch(Rectangle((0, y - H), fai[c] / 1e6, 2 * H, fc="none", ec="#666666", lw=0.35))
        # previous N-gaps: filled interval under the chromosome
        for exact, col, yy in ((False, "#A6A6A6", H + 0.15), (True, "black", H + 0.06)):
            g = n_[(n_.chrom == c) & ((n_.placement != "bracketed") == exact)]
            iv = set(zip(g.start, g.end))
            ax.add_collection(PatchCollection([Rectangle((min(a, (a + b) / 2 - MINW * 5e5) / 1e6, y + yy), max((b - a) / 1e6, MINW), 0.075)
                                               for a, b in iv], fc=col, ec="none"))
        left = 0
        for k in CLASSES:
            v = tab.loc[c, k] / 1e6
            bx.barh(y, v, left=left, height=2 * H + 0.12, color=COLOR[k], lw=0)
            left += v
        bx.barh(y, hd[c], left=left, height=2 * H + 0.12, color=HC, lw=0)
        bx.text(left + hd[c] + 0.6, y, f"{left:.1f}" + (f" + {hd[c]:.1f}" if hd[c] >= 0.05 else ""), va="center", fontsize=5, color="#333333")
    for c, gname in GENES[name]:
        q = r_[(r_.chrom == c) & r_.protein_coding.fillna("").str.split(",").map(lambda v: gname in v)]
        assert len(q), (name, c, gname)
        x = (q.iloc[0].start + q.iloc[0].end) / 2e6
        y = chroms.index(c) - H
        ax.plot([x, x], [y, y - 0.07], color="black", lw=0.4)
        ha = "right" if gname in ("NOTCH2",) or (c == "chr1" and gname == "SRGAP2B") else "left" if c in ("chr1", "chrY", "chr15", "chr16") else "center"
        ax.text(x, y - 0.07, GLAB.get(gname, gname), fontsize=4.8, style="italic", ha=ha, va="bottom")
    ax.set(xlim=(-1, 257), ylim=(len(chroms) - 0.3, -0.75), xlabel="Position in KOREF1-G-TTAGGA (Mb)")
    ax.set_yticks(range(len(chroms)), [c[3:] for c in chroms])
    ax.tick_params(axis="y", length=0)
    bx.set(xlim=(0, 47), ylim=(len(chroms) - 0.3, -0.75), xlabel="Total (Mb)")
    bx.set_yticks([])
    for a in (ax, bx):
        for s in ("top", "right") + (("left",) if a is ax else ()):
            a.spines[s].set_visible(False)
    ax.set_title(f"{name}: {len(r_)} alignment gaps, {r_.length_bp.sum() / 1e6:.1f} Mb (+ {hd.sum():.1f})", loc="left", fontsize=7.5, pad=3)
    fig.text(x0 - 0.045, 0.931, "AB"[j], fontsize=10, fontweight="bold")
axes["Paternal"].set_ylabel("Chromosome", labelpad=1)

def row(y, title, handles):
    fig.text(0.012, y, title, fontsize=6.5, fontweight="bold", va="center")
    fig.legend(handles=handles, ncol=6, loc="center left", bbox_to_anchor=(0.135, y), fontsize=5.8, handlelength=1, columnspacing=1.0)
row(0.989, "Alignment gap", [Patch(fc=COLOR[k], label=LABEL[k]) for k in CLASSES])
row(0.973, "N-gap", [Line2D([], [], color="black", lw=2, label="placed"), Line2D([], [], color="#A6A6A6", lw=2, label="approximate position"),
                     Patch(fc=HC, label="sequence at a placed N-gap that is not an alignment gap (SyRI HDR; + Mb)")])
row(0.957, "Background", [Patch(fc="#EDEDED", ec="#666666", lw=0.35, label="other sequence"), Patch(fc="#BDBDBD", label="other annotated satellite")])

# C: context of the 997 regions
cx = fig.add_axes([0.205, 0.052, 0.285, 0.165])
CTX = [("N-gap, exact", "Also at an N-gap"), ("N-gap, approximate", "In an interval with N-gaps,\nposition approximate"),
       ("beyond previous scaffold end", "Beyond the end of the\nprevious chromosome"), ("no N-gap", "Within the chromosome,\nno N-gap nearby")]
for y, (k, lab) in enumerate(CTX):
    q = R[R.context == k]; left = 0
    for cl in CLASSES:
        v = q[f"{cl}_bp"].sum() / 1e6
        cx.barh(y, v, left=left, color=COLOR[cl], height=0.6, lw=0); left += v
    cx.text(left + 3, y, f"{left:.1f} Mb\n{len(q)} gaps", va="center", fontsize=5.5, linespacing=1.05)
left = 0
for cl in CLASSES:
    v = HD[cl].sum() / 1e6
    cx.barh(4.35, v, left=left, color=COLOR[cl], height=0.6, lw=0); left += v
cx.text(left + 3, 4.35, f"{left:.1f} Mb", va="center", fontsize=5.5)
cx.axhline(3.68, color="#999999", lw=0.5, ls=":")
cx.set_yticks([0, 1, 2, 3, 4.35], [l for _, l in CTX] + ["N-gap only\n(SyRI HDR)"], fontsize=5.8)
cx.set(ylim=(4.85, -0.6), xlim=(0, 195), xlabel="KOREF1-G-TTAGGA sequence (Mb)")
cx.set_title("Alignment gaps in relation to N-gaps", loc="left", fontsize=7.5)
fig.text(0.013, 0.228, "C", fontsize=10, fontweight="bold")

# D: size of both gap types in KOREF1-G-TTAGGA
E = N[N.placement.isin(["within", "between"])].drop_duplicates(["haplotype", "chrom", "start", "end"])
bins = np.arange(0, 8.01, 0.25)
dax = []
for k, (D, col, ttl) in enumerate(((R, "length_bp", f"Alignment gaps (n = {len(R)})"), (E, "filled_bp", f"Intervals at placed N-gaps (n = {len(E)})"))):
    dx = fig.add_axes([0.61, 0.147 - 0.095 * k, 0.375, 0.07]); dax.append(dx); bot = np.zeros(len(bins) - 1)
    for cl in CLASSES:
        n, _ = np.histogram(np.log10(D[D.main_class == cl][col].clip(lower=1)), bins)
        dx.bar(bins[:-1], n, width=0.235, bottom=bot, align="edge", color=COLOR[cl], lw=0); bot += n
    dx.set_xlim(0, 8); dx.set_ylabel("Gaps"); dx.set_xticks(range(0, 9), ["1 bp", "", "100 bp", "", "10 kb", "", "1 Mb", "", "100 Mb"] if k else [""] * 9)
    dx.text(0.0, 1.02, ttl, transform=dx.transAxes, fontsize=7, fontweight="bold", va="bottom")
    m = D[col].median(); dx.plot([np.log10(m)] * 2, [0, bot.max()], color="black", lw=0.8)
    dx.text(6.2, bot.max(), f"median {m / 1e3:.0f} kb", fontsize=5.5, va="top")
    if k:
        dx.axvline(np.log10(500), color="black", lw=0.8, ls="--")
        dx.text(np.log10(500) - 0.08, bot.max(), "500 bp, written for\n97% of the N-gaps", ha="right", va="top", fontsize=5.5)
dx.set_xlabel("Length in KOREF1-G-TTAGGA")
fig.text(0.545, 0.228, "D", fontsize=10, fontweight="bold")
for a in (cx, *dax):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
print("D: n intervals", len(E), "median", E.filled_bp.median(), ">500bp", (E.filled_bp > 500).mean(), ">=100kb", (E.filled_bp >= 1e5).sum(), ">=1Mb", (E.filled_bp >= 1e6).sum())
print("N=500 share of placed", (N.N_bp_prev == 500).mean())
save_fig(fig, f"{A}/results/figures/FigSx_filled_loci")
