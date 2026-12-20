"""Figure 15 (article numbering): Hi-C contacts of both haplotypes. Same matrices as 16_plot_HiC_merged.py (PBMC Hi-C of 2024-11-27, KR-balanced).
A genome-wide map, both haplotypes; B contacts within each chromosome against those with the other chromosomes; C contact band along every chromosome. usage: 17_plot_HiC_message.py <output prefix>"""
import gzip, re, sys
from pathlib import Path
import numpy as np, matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle
D = Path(__file__).resolve().parents[1] / "figure_2024_hicpro/_data"; INK, SUB, PAT, MAT, OK, WARN = "#1F2328", "#5A6270", "#C8392F", "#2F6DB5", "#1F6F78", "#B4530A"
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "text.color": INK, "axes.linewidth": .5})
RED = LinearSegmentedColormap.from_list("r", ["#FFFFFF", "#F6B7A8", "#C8392F", "#5E0F0A"]); BLU = LinearSegmentedColormap.from_list("b", ["#FFFFFF", "#A9C8EA", "#2F6DB5", "#0B2A55"])
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]; FW, FH = 7.1, 8.72; fig = plt.figure(figsize=(FW, FH))
def axes(x, y, w, h): return fig.add_axes([x / FW, 1 - (y + h) / FH, w / FW, h / FH])
def T(x, y, t, **k): fig.text(x / FW, 1 - y / FH, t, **({"va": "center"} | k))
def head(x, y, w, l, t): fig.add_artist(Rectangle((x / FW, 1 - (y + .1) / FH), w / FW, .2 / FH, transform=fig.transFigure, fc=OK, ec="none")); T(x + .05, y, l, fontsize=8.5, fontweight="bold", color="white"); T(x + .22, y, t, fontsize=7.6, fontweight="bold", color="white")
G = {}
for h in (1, 2): z = np.load(D / f"hicpro2024_hap{h}_500kb.npz"); G[h] = (np.nan_to_num(z["C"].astype(float)), {c: (int(s), int(e)) for c, s, e in zip(z["bchrom"].tolist(), z["bstart"], z["bend"])})
# per chromosome pair: mean contacts
ratio = {}
for h, (C, b) in G.items():
    cs = [c for c in CH if c in b]; B = np.array([[C[slice(*b[x]), slice(*b[y])].mean() for y in cs] for x in cs]); o = B[~np.eye(len(cs), dtype=bool)]; ratio[h] = (np.median(np.diag(B)) / np.median(o), np.diag(B).min() / o.max())
print("within / between chromosomes (median), weakest within / strongest between:", ratio)
V = {}
for h, (C, b) in G.items():
    cs = [c for c in CH if c in b]; B = np.array([[C[slice(*b[x]), slice(*b[y])].mean() for y in cs] for x in cs])
    for i, c in enumerate(cs): o = np.delete(B[i], i); k = int(np.argmax(o)); V[h, c] = (B[i, i], np.median(o), o[k], [x for x in cs if x != c][k])
with open(Path(sys.argv[1]).with_suffix(".tsv"), "w") as f:
    f.write("haplotype\tchromosome\twithin\tbetween_median\tbetween_max\tstrongest_partner\twithin_over_median\twithin_over_max\n")
    for (h, c), (a_, m_, x_, k_) in V.items(): f.write(f"{('paternal', 'maternal')[h - 1]}\t{c}\t{a_:.4g}\t{m_:.4g}\t{x_:.4g}\t{k_}\t{a_ / m_:.1f}\t{a_ / x_:.1f}\n")
w_ = np.array([v[0] / v[1] for v in V.values()]); x_ = np.array([v[0] / v[2] for v in V.values()]); print("within/median between per chromosome: range", w_.min().round(1), w_.max().round(1), "median", np.median(w_).round(1), "; within/strongest other: min", x_.min().round(1), min(V, key=lambda k: V[k][0] / V[k][2]), V[min(V, key=lambda k: V[k][0] / V[k][2])][3])
# A
head(.08, .16, 4.02, "A", "Whole genome")
size = {c: max(G[h][1][c][1] - G[h][1][c][0] for h in (1, 2) if c in G[h][1]) for c in CH}; off, tot = {}, 0
for c in CH: off[c] = tot; tot += size[c]
pos = np.concatenate([G[h][0][G[h][0] > 0] for h in (1, 2)]); nA = LogNorm(np.percentile(pos, 75), np.percentile(pos, 99.6)); a = axes(.3, .48, 3.78, 3.78)
for h, cm in ((1, RED), (2, BLU)):
    C, b = G[h]; ix = np.full(tot, -1)
    for c in CH:
        if c in b: s, e = b[c]; ix[off[c]:off[c] + size[c]] = s + np.floor((np.arange(size[c]) + .5) * (e - s) / size[c]).astype(int)
    X = C[np.ix_(np.maximum(ix, 0), np.maximum(ix, 0))]; k = (ix[:, None] >= 0) & (ix[None] >= 0) & (np.triu(np.ones_like(X, bool)) if h == 1 else np.tril(np.ones_like(X, bool), -1)); I = cm(np.clip(nA(np.maximum(X, nA.vmin)).filled(0), 0, 1)); I[~k, 3] = 0; a.imshow(I, interpolation="nearest", rasterized=True, extent=[0, tot, tot, 0])
for c in CH:
    s, e = off[c], off[c] + size[c]; a.add_patch(Rectangle((s, s), size[c], size[c], fill=False, ec=INK, lw=.45)); m = (s + e) / 2; q = 95 if c in ("chr19", "chr21") else 0; a.plot([s, s], [0, s], color="#C9CED6", lw=.25); a.plot([0, s], [s, s], color="#C9CED6", lw=.25)
    a.text(m, -25 - q, c[3:], ha="center", va="bottom", fontsize=5.8); a.text(-25 - q, m, c[3:], ha="right", va="center", fontsize=5.8)
a.set_xticks([]); a.set_yticks([]); a.plot([0, tot], [0, tot], color="white", lw=.5)
a.text(tot * .97, tot * .30, "Paternal", ha="right", color=PAT, fontsize=10, fontweight="bold"); a.text(tot * .03, tot * .80, "Maternal", color=MAT, fontsize=10, fontweight="bold")
# B: how many times more contacts each chromosome has with itself than with the other chromosomes
head(4.22, .16, 2.80, "B", "Contacts within over between chromosomes"); b_ = axes(4.62, .52, 2.36, 3.42); yy = {c: i for i, c in enumerate(CH)}
for h, col, dy in ((1, PAT, -.17), (2, MAT, .17)):
    for c in CH:
        if (h, c) not in V: continue
        a_, m_, x_, k_ = V[h, c]; y = yy[c] + dy; b_.plot([a_ / m_, a_ / x_], [y, y], color=col, lw=.6, alpha=.4, zorder=1)
        b_.scatter([a_ / x_], [y], s=11, fc="white", ec=col, lw=.8, zorder=3); b_.scatter([a_ / m_], [y], s=13, fc=col, ec="none", zorder=3)
b_.set_xscale("log"); b_.set_xlim(1, 3000); b_.axvline(1, color=INK, lw=.8); b_.set_ylim(len(CH) - .4, -.6); b_.set_yticks(range(len(CH))); b_.set_yticklabels([c[3:] for c in CH], fontsize=6); b_.tick_params(axis="y", length=0, pad=2); b_.tick_params(axis="x", labelsize=6, length=2)
b_.set_xticks([1, 10, 100, 1000]); b_.set_xticklabels(["1", "10", "100", "1,000"]); b_.spines[["top", "right", "left"]].set_visible(False); b_.grid(axis="x", color="#E3E6EA", lw=.4); b_.set_axisbelow(True)
b_.set_xlabel("Contacts within the chromosome, fold over\nthe other chromosomes (per 500-kb bin pair)", fontsize=6.4, labelpad=2)
ky = 4.36
for q, (fc, t) in enumerate((("full", "over the median of the other chromosomes"), ("none", "over the strongest other chromosome"))):
    yk = ky + q * .14; x = axes(4.42, yk - .05, .12, .1); x.axis("off"); x.set_xlim(-1, 1); x.set_ylim(-1, 1); x.plot([0], [0], marker="o", ms=4, mfc=INK if fc == "full" else "white", mec=INK, mew=.8); T(4.58, yk, t, fontsize=6.3)
T(4.42, ky + .29, "Paternal", fontsize=6.3, color=PAT, fontweight="bold"); T(4.95, ky + .29, "Maternal", fontsize=6.3, color=MAT, fontweight="bold")
R = Path(__file__).resolve().parents[5]; REP, LOW = {}, []
for h in (1, 2):      # satellite and rDNA arrays (cenSat), segmental duplications and the ampliconic blocks of chromosome Y, merged over 50 kb, >= 0.3 Mb
    f = next((R / f"Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{h}").glob("*.rm.cenSat.bed")); iv = {}
    g_ = next((R / f"Results/KOREF_Assembly/Repeat_Annotation/Segmental_Duplication/Biser/Hap{h}").glob("*.masked.SD.check_overlap.filt_ove*merged.bed"))
    for p_, sat in ((f, 1), (g_, 0)):
        for l in open(p_):
            w_ = l.split("\t")
            if len(w_) < 3 or not w_[1].isdigit() or (sat and not re.search(r"rDNA|hor|mon|HSat|bSat|gSat|mixedAlpha", w_[3], re.I)): continue
            iv.setdefault(w_[0].split("_")[0], []).append((int(w_[1]), int(w_[2])))
    if h == 1:
        for l in gzip.open(R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/annotation/chromosome_Y/KOREF1_HAP1.chrY_regions.bed.gz", "rt"):
            w_ = l.rstrip().split("\t")
            if w_[3].startswith("AMPL"): iv["chrY"].append((int(w_[1]), int(w_[2])))
    REP[h] = {}
    for c, v in iv.items():
        o = []
        for s, e in sorted(v):
            if o and s - o[-1][1] < 5e4: o[-1][1] = max(o[-1][1], e)
            else: o.append([s, e])
        REP[h][c] = [x for x in o if x[1] - x[0] >= 3e5]
# C: contact band along each chromosome (bins rotated by 45 degrees)
head(.08, 4.95, 6.94, "C", "Contacts along each chromosome"); K = 80; DD = {h: np.load(D / f"hicpro2024_hap{h}_perchr_150kb.npz") for h in (1, 2)}
pos = np.concatenate([np.nan_to_num(np.concatenate([np.diagonal(DD[h][c], d) for d in range(2, K)])) for h in (1, 2) for c in DD[h].files]); pos = pos[pos > 0]; nC = LogNorm(np.percentile(pos, 12), np.percentile(pos, 97)); rows = 12; ph, y0 = .285, 5.18; SC = 3.75 / 253
for j, c in enumerate(CH):
    X0, yy = .36 + 4.02 * (j // rows), y0 + (j % rows) * ph; T(X0 - .05, yy + .135, c[3:], ha="right", fontsize=6.8, fontweight="bold")
    for h, cm in ((1, RED), (2, BLU)):
        if c not in DD[h].files: continue
        m = np.nan_to_num(DD[h][c].astype(float)); n = len(m); B = np.zeros((K, 2 * n))
        for d in range(K): v = np.diagonal(m, d); B[d, np.arange(len(v)) * 2 + d] = v; B[d, np.arange(len(v)) * 2 + d + 1] = v
        x = axes(X0, yy + (0 if h == 1 else .15), n * .15 * SC, .12); x.imshow(np.ma.masked_where(B <= 0, B), cmap=cm, norm=nC, aspect="auto", interpolation="nearest", rasterized=True, origin="lower" if h == 1 else "upper"); x.axis("off")
        g = axes(X0, yy + (.122 if h == 1 else .136), n * .15 * SC, .012); g.set_xlim(0, n * .15); g.set_ylim(0, 1); g.axis("off")
        for s, e in REP[h].get(c, []): g.add_patch(Rectangle((s / 1e6, 0), (e - s) / 1e6, 1, fc=INK, ec="none"))
        # share of the positions with few contacts across them (contacts across the position, +-2.1 Mb, below 10% of the chromosome median) that lie in or next to such repeats
        q = np.array([m[max(0, k - 14):k, k:k + 14].mean() for k in range(1, n)]); low = np.where(q < .1 * np.median(q))[0] + 1; near = [any(s - 2.1e6 < k * .15e6 < e + 2.1e6 for s, e in REP[h].get(c, [])) for k in low if 14 <= k <= n - 14]; LOW.append((h, c, len(near), sum(near), [round(k * .15, 1) for k, v in zip([k for k in low if 14 <= k <= n - 14], near) if not v]))
for e in ("png", "pdf"): fig.savefig(f"{sys.argv[1]}.{e}", dpi=400, facecolor="white")
print("bins with few contacts across them", sum(x[2] for x in LOW), "next to repeats", sum(x[3] for x in LOW)); [print(x) for x in LOW if x[4]]
