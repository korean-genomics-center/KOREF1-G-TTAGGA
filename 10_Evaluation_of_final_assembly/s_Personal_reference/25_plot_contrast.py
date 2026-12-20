"""High-contrast version of the overview. Red = wrong or missing on a standard genome, blue = KOREF1. usage: 25_plot_contrast.py <output prefix>"""
import gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl; mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": "#111827", "axes.linewidth": .6})
INK, SUB, CH, RED, RED2, TINT, BLUE, BLUE2, BT = "#111827", "#5B6472", "#1F2937", "#D0112B", "#F0616F", "#FDE3E6", "#0B4FD6", "#5C9BFF", "#E6EFFF"
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; FH = 8.75; fig = plt.figure(figsize=(7.1, FH)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 7.1); ax.set_ylim(FH, 0); ax.axis("off")
T = lambda x, y, s, **k: ax.text(x, y, s, **{"va": "center", **k}); box = lambda x, y, w, h: fig.add_axes([x / 7.1, 1 - (y + h) / FH, w / 7.1, h / FH]); rect = lambda x, y, w, h, c, **k: ax.add_patch(Rectangle((x, y), w, h, fc=c, lw=0, **k))
def band(x, y, w, s, c, h=.25, fs=8): rect(x, y, w, h, c); T(x + w / 2, y + h / 2 + .005, s, ha="center", color="white", fontweight="bold", fontsize=fs)
def head(x, y, l, s, it=None):
    T(x, y, l, fontsize=12, fontweight="bold"); x += .24
    if it: q = T(x, y, it, fontsize=9, fontweight="bold", style="italic"); x = q.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transData.inverted()).x1
    T(x, y, s, fontsize=9, fontweight="bold")
S = pd.read_csv(A / "work/layers_summary.tsv", sep="\t", index_col=0); J = json.loads((A / "work/layers_more.json").read_text()); Q = json.loads((A / "work/verify/isoseq.json").read_text()); K = ("grch38", "chm13"); hap = lambda n: [(S.loc[n + "_h1", k] + S.loc[n + "_h2", k]) / 2 for k in K]
# ---- A: tornado
head(.03, .13, "A", "What KOREF1 data lose on a standard genome"); band(.03, .34, 2.3, "on GRCh38", CH); band(4.77, .34, 2.3, "on T2T-CHM13", CH); T(3.55, .47, "KOREF1", ha="center", fontweight="bold", fontsize=8, color=BLUE)
th = lambda v: f"{v / 1e3:,.0f},000"; miss = [a + b for a, b in zip(hap("cpg_changed"), hap("cpg_absent"))]
at = pd.read_csv(A / "results/atac_realigned.tsv", sep="\t"); at = at[(at.set == "unmatched") & at.result.isin(["no alignment", "(lower by >=20)"])].groupby("genome").reads.sum() / 2; atac = [at[k] for k in K]; print("ATAC", atac)      # script 33, mean of the two haplotypes
L = [("Sequence", "no counterpart", hap("unaligned"), lambda v: f"≥{v / 1e6:.1f} Mb"), ("CpG sites", "missing from the standard", miss, lambda v: f"≥{v / 1e6:.2f} M"), ("Extra CpG sites", "absent from a haplotype", [S.loc["ref_cpg_lost_both", k] + S.loc["ref_cpg_lost_one", k] for k in K], th), ("Iso-Seq reads", "poorer alignment", [Q["grch38"], Q["chm13"]], lambda v: f"{v:,}"), ("ATAC-seq reads", "no or poor alignment", atac, lambda v: f"≥{int(v / 1e3):,},000"), ("Disease genes", "with missing sequence", [J["disease_grch38"], J["disease_chm13"]], lambda v: f"≥{v:,}")]
for i, (a, b, v, f) in enumerate(L):
    y = .7 + i * .325; rect(2.42, y, 2.26, .275, BT); T(3.55, y + .09, a, ha="center", fontweight="bold", fontsize=7.6); T(3.55, y + .2, b, ha="center", color=SUB, fontsize=6.2)
    for j, c in ((0, RED), (1, RED2)):
        w = 2.3 * v[j] / max(v); rect(2.33 - w if j == 0 else 4.77, y, w, .275, c); s = f(v[j]); inside = w > .85
        if j == 0: T(2.24, y + .145, s, ha="right", color="white", fontsize=10, fontweight="bold")
        else: T(4.86 if inside else 4.77 + w + .08, y + .145, s, color="white" if inside else RED, fontsize=10, fontweight="bold")
# ---- B: gene drawings
y0 = 2.93; head(.03, y0, "B", "Example genes in four genomes"); X = ((1.72, 1.28, "GRCh38", CH), (3.04, 1.28, "T2T-CHM13", CH), (4.42, 1.28, "KOREF1 paternal", BLUE), (5.74, 1.33, "KOREF1 maternal", BLUE))
for x, w, s, c in X: band(x, y0 + .2, w, s, c, fs=7.4)
t = pd.read_csv(A / "results/gene_differences.tsv", sep="\t").set_index("gene"); ln = lambda g: np.array([t.loc[g, "len_" + k] for k in ("grch38", "chm13", "hap1", "hap2")]) / 1e3
def arrow(x, y, w, c, h=.15, s=None): ax.add_patch(Polygon([(x, y - h / 2), (x + w - .07, y - h / 2), (x + w, y), (x + w - .07, y + h / 2), (x, y + h / 2)], fc=c, lw=0, zorder=3)); s and T(x + w / 2 - .02, y + .005, s, ha="center", color="white", fontweight="bold", fontsize=6.4, zorder=4)
def gene(x, w, y, c, n, lab, none="no gene"): 
    ax.plot([x + .08, x + w - .08], [y, y], color=c, lw=1.3, zorder=2)
    if not n: rect(x + w / 2 - .34, y - .09, .68, .18, "white", zorder=3); ax.add_patch(Rectangle((x + w / 2 - .34, y - .09), .68, .18, fc="none", ec=c, lw=1, ls=(0, (3, 2)), zorder=4)); T(x + w / 2, y + .005, none, ha="center", color=c, fontweight="bold", fontsize=6.8, zorder=5); return
    gw = .5 if n == 2 else .68; st = x + w / 2 - (n * gw + (n - 1) * .08) / 2
    for i in range(n): arrow(st + i * (gw + .08), y, gw, c, s=lab[i] if lab else None)
def insert(x, w, y, c, s):
    ax.plot([x + .08, x + w - .08], [y, y], color=c, lw=1.3, zorder=2)
    if s: rect(x + w / 2 - .36, y - .095, .72, .19, c, zorder=3); T(x + w / 2, y + .005, s, ha="center", color="white", fontweight="bold", fontsize=6.6, zorder=4)
    else: ax.plot([x + w / 2] * 2, [y - .08, y + .08], color=c, lw=1.3, zorder=3); T(x + w / 2 + .06, y - .07, "missing", color=c, fontweight="bold", fontsize=6.8)
def length(x, w, y, c, v, mx, s): rect(x + .08, y - .075, max(.015, (w - .62) * v / mx), .15, c, zorder=3); T(x + .08 + max(.015, (w - .62) * v / mx) + .05, y + .005, s, color=c, fontweight="bold", fontsize=7)
ar = ln("ARHGEF18"); ar = ar - ar[0]; lp = ln("LPA")
ROW = [("UGT2B17", "steroid and drug metabolism", gene, [(1, None), (1, None), (0, None), (0, None)], "rr"), ("LCE3B, LCE3C", "psoriasis", gene, [(2, None), (2, None), (0, None, "no genes"), (0, None, "no genes")], "rr"), ("CYP2D6", "metabolism of many drugs", gene, [(1, ["*1"]), (1, ["*2"]), (2, ["*36", "*10"]), (1, ["*2"])], "rr"), ("APOBEC3B", "mutagenesis in cancer", gene, [(1, None), (1, None), (1, None), (0, None)], "rr"), ("LPA", "lipoprotein(a), heart disease", length, [(v, lp.max(), f"{v:.0f} kb") for v in lp], "rr"), ("ARHGEF18", "retinitis pigmentosa; repeat", length, [(v, ar.max(), f"+{v:.0f} kb" if v else "0") for v in ar], "rr"), ("SAR1B", "chylomicron retention disease", insert, [(None,), (None,), ("+2.6 kb",), ("+2.6 kb",)], "rr"), ("LCLAT1", "unmethylated Alu at the promoter", insert, [(None,), (None,), ("Alu, 25 CpG",), (None,)], "rr")]
H = .335
for i, (g, d, f, v, _) in enumerate(ROW):
    y = y0 + .5 + i * H; T(.03, y + .1, g, fontweight="bold", style="italic", fontsize=8); T(.03, y + .225, d, color=SUB, fontsize=6.1)
    for j, (x, w, _, _) in enumerate(X):
        rect(x, y, w, H - .045, TINT if j < 2 else BT)
        if f is insert and j == 3 and v[j][0] is None: ax.plot([x + .08, x + w - .08], [y + .145] * 2, color=BLUE, lw=1.3); T(x + w / 2, y + .07, "no Alu", ha="center", color=BLUE, fontsize=6.8, fontweight="bold"); continue
        f(x, w, y + .145, RED if j < 2 else BLUE, *v[j])
# ---- C-E: before / after
y0 = 6.42; P3 = ((.03, 2.28), (2.43, 2.28), (4.83, 2.24))
def pair(x, w, a="on GRCh38", b="on KOREF1"): h = (w - .06) / 2; band(x, y0 + .36, h, a, CH, .21, 7); band(x + h + .06, y0 + .36, h, b, BLUE, .21, 7); return x, x + h + .06, h
def clean(b): b.spines[["top", "right", "left"]].set_visible(False); b.set_yticks([]); b.tick_params(length=2, pad=1.5, labelsize=6.2); b.patch.set_alpha(0)
x, w = P3[0]; head(x, y0, "C", ": misplaced reads", "KMT2C"); T(x + .24, y0 + .2, "Kleefstra syndrome 2, cancer", color=SUB, fontsize=6.4); a, b_, h = pair(x, w); z = np.load(W / "kmt2c_depth.npz"); bn = lambda v: v[:len(v) // 1000 * 1000].reshape(-1, 1000).mean(1); o, f = bn(z["grch38"][0]), bn(z["grch38"][1])
for xx, ff, c in ((a, f, RED), (b_, 0 * f, BLUE)):
    b = box(xx, y0 + .62, h, 1.3); q = np.arange(len(o)); b.fill_between(q, 0, o, color="#9CA3AF" if c == RED else BLUE, lw=0, step="mid")
    if c == RED: b.fill_between(q, o, o + ff, where=ff > 0, color=RED, lw=0, step="mid")
    b.set_xlim(-2, 303); b.set_ylim(0, 430); clean(b); b.set_xticks([0, 300]); b.set_xticklabels(["0", "300 kb"]); [l.set_ha(q) for l, q in zip(b.get_xticklabels(), ("left", "right"))]
T(a + .04, y0 + .86, "330", color=RED, fontsize=15, fontweight="bold"); T(a + .04, y0 + 1.05, "foreign\nreads", color=RED, fontweight="bold", va="top", linespacing=1.05); T(b_ + .06, y0 + .86, "Even", color=BLUE, fontsize=15, fontweight="bold"); T(b_ + .06, y0 + 1.05, "depth", color=BLUE, fontweight="bold", va="top"); T(a, y0 + 2.2, "HiFi read depth; even on T2T-CHM13 as well", color=SUB, fontsize=6.2)
x, w = P3[1]; head(x, y0, "D", "False methylation"); v = np.load(A / "work/verify/wgbs_allele.npz"); N, gr = v["N"], v["group"]; al = N.sum((1, 2)); raw = np.where(al.sum(1) >= 10, 100 * al[:, 1] / np.maximum(al.sum(1), 1), np.nan)
st = N.sum(3); lost = st[:, :, 0] / np.maximum(st.sum(2), 1); use = (lost >= .2) & (lost <= .8) & (st.sum(2) >= 10); kn = (N[:, :, 1] * use[:, :, None]).sum(1); true = np.where(kn.sum(1) >= 5, 100 * kn[:, 1] / np.maximum(kn.sum(1), 1), np.nan); k = (gr == 1) & np.isfinite(raw) & np.isfinite(true); F, M = raw[k], true[k]; print("D", k.sum(), np.median(F), np.median(M))
T(x + .24, y0 + .2, f"{k.sum():,} CpG sites lost on one haplotype", color=SUB, fontsize=6.4); a, b_, h = pair(x, w, b="by KOREF1 allele")
for xx, v, c in ((a, F, RED), (b_, M, BLUE)): b = box(xx + .02, y0 + .95, h - .04, .97); q, e = np.histogram(v, bins=np.arange(0, 101, 5)); b.bar(e[:-1], q / q.max(), width=4.5, align="edge", color=c); b.set_xlim(0, 100); clean(b); b.set_xticks([0, 50, 100]); b.set_xticklabels(["0", "50", "100%"]); b.get_xticklabels()[0].set_ha("left"); b.get_xticklabels()[2].set_ha("right")
T(a + .06, y0 + .77, f"{np.median(F):.0f}%", color=RED, fontsize=15, fontweight="bold"); T(b_ + .06, y0 + .77, f"{np.median(M):.0f}%", color=BLUE, fontsize=15, fontweight="bold"); T(a, y0 + 2.2, "5mC from the same bisulfite reads", color=SUB, fontsize=6.2)
x, w = P3[2]; head(x, y0, "E", ": hidden silence", "LINC02470"); T(x + .24, y0 + .2, "paternal haplotype nearly silent", color=SUB, fontsize=6.4); a, b_, h = pair(x, w, "haploid genome", "diploid KOREF1"); G = pd.read_csv(A / "work/gene_table.tsv", sep="\t", low_memory=False).set_index("gene").loc["LINC02470"]
tss = next(int(l.split("\t")[4]) for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "rt") if "gene_name=LINC02470;" in l and l.split("\t")[2] == "gene" and l.startswith("chr12\t")); z, q = np.load(A / "work/cpg_chr12.npz"), np.load(A / "work/wgbs_chr12.npz"); k = (np.abs(z["g_pos"] - tss) <= 670) & (q["n"] >= 5); wg = (100 * q["m"][k] / q["n"][k]).mean(); print("LINC02470 TSS", tss, "CpG", k.sum(), "bisulfite mean", wg)
for i, (s, m, u, v, fm) in enumerate((("5mC", wg, G.m1, G.m2, "{:.0f}%"), ("ATAC", G.at1 + G.at2, G.at1, G.at2, "{:,.0f}"), ("RNA", G.ra + G.rb, G.ra, G.rb, "{:,.0f}"))):
    y = y0 + .68 + i * .47; mx = max(m, u, v); ww = h - .5; T(a, y + .02, s, fontweight="bold", fontsize=7); rect(a, y + .1, ww * m / mx, .2, RED); T(a + ww * m / mx + .05, y + .205, fm.format(m), color=RED, fontweight="bold", fontsize=8)
    for j, (n, c, nm) in enumerate(((u, BLUE, "paternal"), (v, BLUE2, "maternal"))): rect(b_, y + .0 + j * .17, max(.012, ww * n / mx), .145, c); T(b_ + ww * n / mx + .05, y + .075 + j * .17, fm.format(n), color=c, fontweight="bold", fontsize=7.4)
T(a, y0 + 2.2, "one merged value", color=SUB, fontsize=6.2); rect(b_, y0 + 2.16, .08, .08, BLUE); T(b_ + .11, y0 + 2.2, "paternal", color=SUB, fontsize=6.2); rect(b_ + .53, y0 + 2.16, .08, .08, BLUE2); T(b_ + .64, y0 + 2.2, "maternal", color=SUB, fontsize=6.2)
for e in ("png", "pdf"): fig.savefig(f"{sys.argv[1]}.{e}", dpi=300, facecolor="white")
