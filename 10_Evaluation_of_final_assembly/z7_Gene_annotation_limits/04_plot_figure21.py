#!/usr/bin/env python3
"""Figure 21 (article numbering): the 1,552 genes that the KOREF1-G-TTAGGA annotation initially labelled unknown likely coding.
A share of the assembly against share of these genes in segmental duplications, satellites, and near centromeres and chromosome ends
B what lies at their locus in CHM13 or the GRCh38 primary assembly, divided by how their coding sequence lies on the exons of the annotated gene (11)
C the CYP2D locus: alignment of GRCh38 to both KOREF1 haplotypes, exons coloured by the gene they come from, ONT reads that span both CYP2D6-like copies
D genes of the medically relevant gene list at which a gene initially labelled unknown likely coding lies, and whether the annotation names them
E the REXO1L array on chromosome 8 in twelve haplotypes
F the HLA-DR locus: PRKRAP1 on the paternal haplotype
G PRKRAP1 in every haplotype that carries it, against the coding sequence of PRKRA
H the two genes without alignment to CHM13 or the GRCh38 primary assembly: identity in every haplotype
Inputs: work/ulc_context.tsv, work/genome_context.tsv (00), results/family_loci.tsv (03), work/unaligned/*.paf (05), results/unaligned_models_presence.tsv (06), results/medical_genes_ulc.tsv (08),
        results/gene_overlap_check.tsv (11), results/cyp2d_copies.tsv, results/cyp2d_exons.tsv, work/cyp2d/exons.tsv (09), work/tracks21/*.tsv, results/prkrap1_copies.tsv (10), 52_PersonalRef_GenomeWide/results/hla_types.tsv,
        13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv
usage: 04_plot_figure21.py [out prefix]  (default: results/Figure21_gene_annotation_limits.{png,pdf})"""
import re, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyArrow
A = Path(__file__).resolve().parent.parent; P1 = A.parents[1]
OUTP = sys.argv[1] if len(sys.argv) > 1 else str(A / "results/Figure21_gene_annotation_limits")
PAT, MAT, INK, INK2, GREY, LG, HL, KO, D7 = "#C8392F", "#2F6DB5", "#1F2328", "#5A6270", "#B4BAC3", "#E9ECF0", "#B4530A", "#1F6F78", "#8E7CC3"; HLL, KOL = "#F4E6DC", "#D6E7E8"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.linewidth": .6, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": 5.8, "hatch.linewidth": .5, "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.cal": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.bfit": "Arial:italic:bold"})
GI, GB = (lambda g: "-".join(rf"$\mathcal{{{x}}}$" for x in g.split("-"))), (lambda g: "-".join(rf"$\mathbfit{{{x}}}$" for x in g.split("-")))     # gene names in italics inside a sentence, regular and bold
tsv = lambda p: pd.read_csv(A / p, sep="\t")
t = pd.read_csv(P1 / "analyses/13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv", sep="\t")
d = tsv("work/ulc_context.tsv").merge(t, left_on=["gene_id", "chrom", "start"], right_on=["gene_id", "koref1_chrom", "koref1_start"], validate="one_to_one"); assert len(d) == len(t) == 1552
G = pd.read_csv(A / "work/genome_context.tsv", sep="\t", index_col=0)["bases"]; BL = tsv("work/tracks21/blocks.tsv")
W, H = 7.2, 9.62; fig = plt.figure(figsize=(W, H)); axi = lambda x, y, w, h: fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])     # inches from the top left corner
lab = lambda x, y, s, txt: (fig.text(x / W, 1 - y / H, s, fontsize=10, fontweight="bold", va="top"), fig.text((x + .2) / W, 1 - (y + .02) / H, txt, fontsize=7.2, fontweight="bold", va="top"))
def leg(x, y, items, ncol, **k): fig.legend([i[0] for i in items], [i[1] for i in items], fontsize=5.6, frameon=False, loc="upper left", bbox_to_anchor=(x / W, 1 - y / H), ncol=ncol, borderpad=0, borderaxespad=0, handletextpad=.4, columnspacing=1.1, handlelength=1.2, **k)
box = lambda c, ec=None, h=None, lw=.6: Rectangle((0, 0), 1, 1, fc=c, ec=ec or c, hatch=h, lw=lw)
# ---- A
lab(.06, .06, "A", "Concentrated in duplications and near telomeres")
ax = axi(1.12, .46, 1.95, 1.05); dot = lambda c: plt.Line2D([], [], marker="o", color=c, lw=0, ms=4.6)
leg(1.12, .27, [(dot(GREY), "Share of the assembly"), (dot(INK2), "Share of the 1,552 genes")], 2)
rows = [("Segmental duplication", G["SD"], (d.seq_class == "SD").sum()), ("≤5 Mb from a telomere", G["near_end"], d.near_end_5Mb.sum()), ("≤5 Mb from a centromere", G["near_centromere"], d.near_centromere_5Mb.sum()), ("Satellite", G["satellite"], (d.seq_class == "satellite").sum())]
for i, (nm, g, m) in enumerate(rows):
    g, m = 100 * g / G["all"], 100 * m / len(d); s = np.sign(m - g); hi = m / g > 3; mc = HL if hi else INK2
    if i % 2 == 0: ax.axhspan(-i - .5, -i + .5, color="#F6F7F9", lw=0, zorder=0)
    ax.plot([g, m], [-i, -i], color="#D9B99F" if hi else "#D5D9DE", lw=2, zorder=1); ax.scatter([g], [-i], s=26, color=GREY, zorder=3); ax.scatter([m], [-i], s=30, color=mc, zorder=3)
    ax.text(g - s * 1.4, -i, f"{g:.1f}", ha="right" if s > 0 else "left", va="center", fontsize=5.8, color=INK2); ax.text(m + s * 1.4, -i, f"{m:.1f}", ha="left" if s > 0 else "right", va="center", fontsize=6, color=mc, fontweight="bold" if hi else "normal")
    ax.text(43, -i, f"{m / g:.1f}×", ha="right", va="center", fontsize=8 if hi else 6.2, fontweight="bold" if hi else "normal", color=mc)
ax.set_yticks([-i for i in range(4)], [r[0] for r in rows], fontsize=6); ax.tick_params(axis="y", length=0); ax.set_xlim(-1.6, 43); ax.set_ylim(-3.5, .5); ax.set_xticks([0, 10, 20, 30]); ax.set_xlabel("Share (%)", fontsize=6, labelpad=1)
# ---- B
lab(3.45, .06, "B", "Most lie at annotated genes, but only 40% match their exons")
ax = axi(4.62, .62, 2.25, .89); ov = tsv("results/gene_overlap_check.tsv"); d["qid"] = d.hap + "__" + d.gene_id; d = d.merge(ov[["qid", "best_class"]], on="qid", validate="one_to_one"); assert len(d) == 1552
GR = [(("CDS", "exon"), "≥50% on its exons", HL), (("part",), "<50% on its exons", "#E3B48F"), (("intron",), "In an intron", "#8FB9BD"), (("antisense",), "On the opposite strand", KO), (("none",), "Off the gene", "#B9C0C9")]
ORD = [("rediscovered_pcg", "Protein-coding gene"), ("rediscovered_noncoding", "Noncoding or pseudogene"), ("unannotated_locus", "No annotated gene"), ("present_divergent", "Copy <90% identical"), ("koref1_specific_unmapped", "<50% of length aligned")]
for i, (s, _) in enumerate(ORD):
    sub = d[d.transfer_status == s]; left = 0
    for g, _, col in (GR if i < 2 else [(tuple(d.best_class.unique()), "", "#B9C0C9")]):
        v = int(sub.best_class.isin(g).sum())
        if v: ax.barh(-i, v, .74, left=left, color=col, ec="white", lw=.5)
        if v >= 45 and i < 2: ax.text(left + v / 2, -i, str(v), ha="center", va="center", fontsize=5.6, color="white" if col in (HL, KO) else INK, fontweight="bold" if col == HL else "normal")
        left += v
    ax.text(left + 12, -i, f"{len(sub):,}", va="center", fontsize=6, fontweight="bold")
hit = d[d.transfer_status.isin(["rediscovered_pcg", "rediscovered_noncoding"])]; nk, nx = len(hit), int(hit.best_class.isin(["CDS", "exon"]).sum()); print("on an annotated gene", nk, "at least half of the coding sequence on its exons", nx, hit.best_class.value_counts().to_dict())
ax.text(815, .12, f"{100 * nx / len(d):.1f}%", va="center", fontsize=9, fontweight="bold", color=HL); ax.text(815, -.48, f"{nx} genes match", va="center", fontsize=5.6, color=HL); ax.text(815, -.95, "annotated exons", va="center", fontsize=5.6, color=HL)
ax.set_yticks([-i for i in range(5)], [x for _, x in ORD], fontsize=6); ax.tick_params(axis="y", length=0); ax.set_xlim(0, 1030); ax.set_xticks([0, 200, 400, 600]); ax.set_xlabel("Genes", fontsize=6, labelpad=1); ax.set_ylim(-4.5, .5)
leg(3.65, .27, [(box(c), x) for _, x, c in GR], 3)
# ---- ribbons
def ribbon(ax, x0, x1, y0, z0, z1, y1, col, a):              # between (x0,x1) at y0 and (z0,z1) at y1
    u = np.linspace(0, 1, 30); w = 3 * u ** 2 - 2 * u ** 3; L = np.c_[x0 + (z0 - x0) * w, y0 + (y1 - y0) * u]; Rr = np.c_[x1 + (z1 - x1) * w, y0 + (y1 - y0) * u]
    ax.add_patch(Polygon(np.r_[L, Rr[::-1]], fc=col, ec="none", alpha=a, zorder=0))
shade = lambda q: .25 + .75 * np.clip((q - .90) / .10, 0, 1)   # opacity of a ribbon: 90% to 100% identity
# ---- C
lab(.06, 1.94, "C", f"A real second {GB('CYP2D6')}-like copy on the paternal haplotype was left without a name")
ax = axi(1.12, 2.30, 5.95, 1.55); ax.axis("off")
cp, ex = tsv("results/cyp2d_copies.tsv"), tsv("results/cyp2d_exons.tsv"); rd = tsv("work/tracks21/cyp2d_ont_reads.tsv"); B = BL[BL.locus == "CYP2D"]
gx = pd.DataFrame([(int(r.split(":")[1].split("-")[0]), int(r.split("-")[1]), n.split("_ex")[0], int(n.split("_ex")[1])) for r, n in (l.rstrip("\n").split("\t")[:2] for l in open(A / "work/cyp2d/exons.tsv"))], columns=["s", "e", "g", "n"])
g38 = cp[cp.assembly == "GRCh38"].set_index("annotation_name"); proj = lambda hp, p: next(int(r.koref1_start + p - r.grch38_start) for r in B[B.haplotype == hp].itertuples() if r.grch38_start <= p <= r.grch38_end)
x6 = int(gx[gx.g == "CYP2D6"].s.min()); ORG = {"GRCh38": x6, "paternal": proj("paternal", x6), "maternal": proj("maternal", x6)}   # x = 0 at the end of CYP2D6 exon 9 on every sequence
INS = int(B[B.haplotype == "paternal"].koref1_start.max() - B[B.haplotype == "paternal"].koref1_end.min()); print("extra sequence", INS, ORG)
Y = {"maternal": 2.0, "GRCh38": 1.0, "paternal": 0.0}; h = .13
for r in B.itertuples():
    a, b, k0, k1 = [(v - o) / 1e3 for v, o in ((r.grch38_start, ORG["GRCh38"]), (r.grch38_end, ORG["GRCh38"]), (r.koref1_start, ORG[r.haplotype]), (r.koref1_end, ORG[r.haplotype]))]
    s = 1 if r.haplotype == "maternal" else -1; ribbon(ax, max(a, -3.2), min(b, 29.0), 1 + s * h, max(k0, -3.2), k1 - max(0, b - 29.0), Y[r.haplotype] - s * h, "#CCD3DB", .75)
pb = B[B.haplotype == "paternal"].sort_values("koref1_start"); i0, i1 = [(v - ORG["paternal"]) / 1e3 for v in (pb.koref1_end.iloc[0], pb.koref1_start.iloc[1])]
ax.add_patch(Rectangle((i0, -h), i1 - i0, 2 * h, fc=HLL, ec="none", zorder=1)); ax.annotate("", xy=(i0, .30), xytext=(i1, .30), arrowprops=dict(arrowstyle="<->", color=HL, lw=.7, shrinkA=0, shrinkB=0)); ax.text((i0 + i1) / 2, .35, f"{i1 - i0:.1f} kb extra sequence", ha="center", va="bottom", fontsize=5.8, color=HL, fontweight="bold", bbox=dict(fc="white", ec="none", pad=.4), zorder=5)
for k, y in Y.items():
    o = ORG[k]; xe = 29.0 if k != "paternal" else 43.1; ax.plot([-3.2, xe], [y, y], color=INK2, lw=.8, zorder=2)
    nm, pos, col = {"GRCh38": ("GRCh38", "chr22:42.13 Mb", INK), "paternal": ("KOREF1 paternal", "chr22:42.38 Mb", PAT), "maternal": ("KOREF1 maternal", "chr22:40.59 Mb", MAT)}[k]
    ax.text(-3.6, y + .07, nm, ha="right", va="center", fontsize=6.2, fontweight="bold", color=col); ax.text(-3.6, y - .14, pos, ha="right", va="center", fontsize=5.2, color=INK2)
    q_ = (lambda p: p) if k == "GRCh38" else (lambda p: proj(k, p)); C = []           # copies: gene of the GRCh38 exon coordinates, shift, label, initially unknown likely coding, first position of the copy
    C.append(("CYP2D6", 0, "CYP2D6", 0)); C.append(("CYP2D7", 0, "CYP2D7", 0))
    if k == "paternal": C.append(("CYP2D6", INS, None, 1)); assert len(cp[(cp.assembly == k) & (cp.initially_unknown_likely_coding == "yes")]) == 1
    for g, sh, nm_, un in C:
        E = gx[gx.g == g]; a, b = (q_(int(E.s.min())) + sh - o) / 1e3, (q_(int(E.e.max())) + sh - o) / 1e3
        ax.add_patch(Rectangle((a - .12, y - h), b - a + .24, 2 * h, fc="white", ec=HL if un else GREY, lw=1.3 if un else .6, zorder=3))
        for q in E.itertuples():
            p0, p1 = q_(q.s) + sh, q_(q.e) + sh; org = g
            if k != "GRCh38": z = ex[(ex.haplotype == k) & (ex.exon == q.n) & ((ex.position - p0).abs() < 900)]; assert len(z) == 1, (k, g, q.n, len(z)); org = z.origin.iloc[0]
            ax.add_patch(Rectangle(((p0 - o) / 1e3, y - h + .015), max((p1 - p0) / 1e3, .16), 2 * h - .03, fc=KO if org == "CYP2D6" else (D7 if org == "CYP2D7" else GREY), ec="none", zorder=4))
        ax.text((a + b) / 2, y - h - .05, "no name in the annotation" if un else nm_, ha="center", va="top", fontsize=5.8, color=HL if un else INK, fontweight="bold" if un else "normal", fontstyle="normal" if un else "italic", zorder=6, bbox=dict(fc="white", ec="none", pad=.3, alpha=.75))
    a, b = (q_(int(g38.start["CYP2D8P"])) - o) / 1e3, (q_(int(g38.end["CYP2D8P"])) - o) / 1e3; ax.add_patch(Rectangle((a, y - h), b - a, 2 * h, fc=LG, ec=GREY, lw=.6, zorder=3)); ax.text((a + b) / 2, y - h - .05, "CYP2D8P", ha="center", va="top", fontsize=5.8, fontstyle="italic", zorder=6, bbox=dict(fc="white", ec="none", pad=.3, alpha=.75))
sp = rd[rd.spans_both == 1]; y0 = -.42; o = ORG["paternal"]
for i, r in enumerate(sp.sort_values("start").itertuples()): ax.plot([max((r.start - o) / 1e3, -3.2), min((r.end - o) / 1e3, 43.1)], [y0 - i * .0118] * 2, color=KO, lw=.42, alpha=1 if i % 2 else .55, solid_capstyle="butt")
yb = y0 - len(sp) * .0118; ax.text(-3.6, (y0 + yb) / 2 + .07, f"{len(sp)} ONT reads", ha="right", va="center", fontsize=6, color=KO, fontweight="bold"); ax.text(-3.6, (y0 + yb) / 2 - .14, "across both copies", ha="right", va="center", fontsize=5.2, color=INK2)
ax.plot([38.1, 43.1], [2.1, 2.1], color=INK, lw=1); ax.text(40.6, 2.16, "5 kb", ha="center", va="bottom", fontsize=5.6); ax.set_xlim(-3.2, 43.2); ax.set_ylim(yb - .02, 2.3)
leg(1.12, 2.13, [(box(KO), f"Exon closest to {GI('CYP2D6')}"), (box(D7), f"Exon closest to {GI('CYP2D7')}"), (box("white", HL, lw=1.2), "Copy initially labelled unknown likely coding"), (box("#CCD3DB"), "Aligned sequence")], 4)
# ---- D
lab(.06, 4.06, "D", "Medically relevant genes are left without a name")
M = tsv("results/medical_genes_ulc.tsv").set_index("gene"); OK = ("gene not named", "extra copy"); M = M[M.paternal_kind.isin(OK) | M.maternal_kind.isin(OK)].drop("XKRY")   # XKRY is a pseudogene and its second copy (chrY:18.77 Mb) is annotated as XKRYP7
REL = {"OTOA": "Deafness, DFNB22", "SHOX": "Léri-Weill dyschondrosteosis", "FA2H": "Spastic paraplegia 35", "NPHP1": "Nephronophthisis 1", "TNFRSF13B": "Common variable immunodeficiency 2", "CHD1L": "–", "PSMD7": "–", "CYP2D6": "Metabolism of many drugs"}
assert set(REL) == set(M.index); ax = axi(.12, 4.28, 3.15, 1.74); ax.axis("off"); n = len(REL); X = {"paternal": 2.02, "maternal": 2.60}; tw = .54
for hp, c in (("paternal", PAT), ("maternal", MAT)): ax.text(X[hp] + tw / 2, .62, hp.capitalize(), ha="center", va="bottom", fontsize=6, fontweight="bold", color=c)
ax.text(0, .62, "Gene", fontsize=5.8, va="bottom", color=INK2); ax.text(.60, .62, "Condition or use", fontsize=5.8, va="bottom", color=INK2); ax.plot([0, 3.15], [.55, .55], color=INK, lw=.7)
for i, (g, rel) in enumerate(REL.items()):
    r = M.loc[g]
    if i % 2 == 0: ax.add_patch(Rectangle((0, -i - .5), 2.0, 1, fc="#F6F7F9", ec="none", zorder=0))
    ax.text(.02, -i, g, fontsize=6.2, va="center", fontstyle="italic", fontweight="bold"); ax.text(.60, -i, rel, fontsize=5.4, va="center", color=INK2)
    for hp in X:
        if r.chrom == "chrY" and hp == "maternal": ax.text(X[hp] + tw / 2, -i, "–", ha="center", va="center", fontsize=6, color=INK2); continue
        un = r[f"{hp}_named"] == 0; extra = r[f"{hp}_kind"] == "extra copy"
        ax.add_patch(Rectangle((X[hp], -i - .42), tw / 2 if extra else tw, .84, fc=HL if un else KOL, ec="none"))
        if extra: ax.add_patch(Rectangle((X[hp] + tw / 2, -i - .42), tw / 2, .84, fc=HL, ec="none")); ax.text(X[hp] + tw / 4, -i, "1", ha="center", va="center", fontsize=5.6, color=KO); ax.text(X[hp] + 3 * tw / 4, -i, "+1", ha="center", va="center", fontsize=5.6, color="white", fontweight="bold")
        else: ax.text(X[hp] + tw / 2, -i, "no name" if un else "named", ha="center", va="center", fontsize=5.5, color="white" if un else KO, fontweight="bold" if un else "normal")
ax.plot([0, 3.15], [-n + .46] * 2, color=INK, lw=.7); ax.text(3.15, -n + .3, "+1: one more copy, without a name", ha="right", va="top", fontsize=5.4, color=HL); ax.set_xlim(0, 3.15); ax.set_ylim(-n - .3, 1.0)
# ---- E
lab(3.45, 4.06, "E", f"One array, {GB('REXO1L')}, holds {len(d[d.assigned_gene_name.fillna('').str.startswith('REXO1L') & (d.chrom == 'chr8')])} of the 1,552 genes")
L = tsv("results/family_loci.tsv"); L = L[(L.family == "REXO1L") & (L.status == "copy")]
HAP = [("KOREF1_pat", "KOREF1 paternal"), ("KOREF1_mat", "KOREF1 maternal"), ("CN1_pat", "CN1 paternal"), ("CN1_mat", "CN1 maternal"), ("YAO_pat", "T2T-YAO paternal"), ("YAO_mat", "T2T-YAO maternal"), ("HG002_pat", "HG002 paternal"), ("HG002_mat", "HG002 maternal"), ("I002C_pat", "I002C paternal"), ("I002C_mat", "I002C maternal"), ("CHM13", "T2T-CHM13"), ("GRCh38", "GRCh38")]
ax = axi(4.42, 4.44, 1.80, 1.33); ax2 = axi(6.32, 4.44, .58, 1.33); rx = d[d.assigned_gene_name.fillna("").str.startswith("REXO1L") & (d.chrom == "chr8")]; nu = 0
for i, (k, nm) in enumerate(HAP):
    c = L[L.assembly == k].sort_values("start"); x0 = c.start.min(); mid = (c.start + c.end) / 2; ko = k.startswith("KOREF1")
    if i % 2 == 0:
        for a_ in (ax, ax2): a_.axhspan(-i - .5, -i + .5, color="#F6F7F9", lw=0, zorder=0)
    u = np.zeros(len(c), bool)
    if ko:
        z = rx[rx.haplotype == ("paternal" if k.endswith("pat") else "maternal")]; zs, ze = z.koref1_start.values, z.koref1_end.values if "koref1_end" in z else z.end.values
        u = np.array([bool(((zs < e) & (ze > s)).any()) for s, e in zip(c.start, c.end)]); nu += int(u.sum())
    ax.vlines((mid[~u] - x0) / 1e6, -i - .34, -i + .34, color=INK if ko or k == "GRCh38" else "#8B95A1", lw=.45); ax.vlines((mid[u] - x0) / 1e6, -i - .34, -i + .34, color=HL, lw=.5)
    ax2.barh(-i, u.sum(), .68, color=HL, lw=0); ax2.barh(-i, (~u).sum(), .68, left=u.sum(), color=INK if ko or k == "GRCh38" else "#C3C9D1", lw=0); print(nm, len(c), "copies,", u.sum(), "initially labelled unknown likely coding") if ko else None; ax2.text(len(c) + 4, -i, len(c), va="center", fontsize=5.8, fontweight="bold" if ko or k == "GRCh38" else "normal")
print("REXO1L copies that carry a gene initially labelled unknown likely coding", nu, "genes on the array", len(rx))
for a_ in (ax, ax2): a_.set_ylim(-len(HAP) + .5, .5); a_.tick_params(axis="y", length=0)
ax.set_yticks([-i for i in range(len(HAP))], [x for _, x in HAP], fontsize=5.8); ax2.set_yticks([]); ax2.set_xlim(0, 140); ax2.set_xticks([0, 100]); ax2.set_xlabel("Copies", fontsize=6, labelpad=1)
for tl, (k, _) in zip(ax.get_yticklabels(), HAP): tl.set_color(PAT if k == "KOREF1_pat" else MAT if k == "KOREF1_mat" else INK); tl.set_fontweight("bold" if k.startswith("KOREF1") or k == "GRCh38" else "normal")
ax.spines["left"].set_visible(False); ax.set_xlim(-.02, 1.6); ax.set_xticks([0, .5, 1, 1.5]); ax.set_xlabel("Distance from the first copy (Mb)", fontsize=6, labelpad=1)
leg(4.42, 4.28, [(box(HL), "Copy initially labelled unknown likely coding"), (box(INK), "Other copy")], 2)
# ---- F
lab(.06, 6.20, "F", f"{GB('PRKRAP1')} comes with the {GB('HLA-DRB4')} haplotype")
ax = axi(1.02, 6.42, 2.55, 1.42); ax.axis("off"); B = BL[(BL.locus == "HLA-DR") & (BL.grch38_end - BL.grch38_start >= 2500) & (BL.strand == "+")]
HT = pd.read_csv(P1 / "analyses/52_PersonalRef_GenomeWide/results/hla_types.tsv", sep="\t"); ref = pd.read_csv(A / "work/unaligned/mhc_genes.ref.tsv", sep="\t", header=None, names=["c", "s", "e", "g", "st"])
gene = {"GRCh38": [(r.g[4:], r.s, r.e) for r in ref[(ref.c == "chr6") & ref.g.isin(["HLA-DRA", "HLA-DRB1", "HLA-DQA1"])].itertuples()]}; gene["GRCh38"].append(("DRB5",) + tuple(ref[(ref.c == "chr6") & (ref.g == "HLA-DRB5")][["s", "e"]].iloc[0]))
for k, hh, drb in (("paternal", 1, "DRB4"), ("maternal", 2, "DRB3")):
    v = {}
    for l in open(A / f"work/unaligned/mhc_genes.hap{hh}.paf"):
        x = l.split("\t"); g = x[0].split("|")[0][4:]
        if g in ("DRA", "DQA1") and int(x[9]) / int(x[1]) > .85: v.setdefault(g, (g, 32_300_000 + int(x[7]), 32_300_000 + int(x[8])))
    q = HT[(HT.sequence == f"KOREF1 {k}") & (HT.mismatches <= 1)].set_index("locus"); gene[k] = list(v.values()) + [(g, int(q.start[g]), int(q.end[g])) for g in (drb, "DRB1")]; print(k, gene[k])
ORG = {k: next(s for g, s, _ in v if g == "DRA") for k, v in gene.items()}; XE = 298
for r in B.itertuples():
    s = 1 if r.haplotype == "maternal" else -1; a, b, k0, k1 = [(v - o) / 1e3 for v, o in ((r.grch38_start, ORG["GRCh38"]), (r.grch38_end, ORG["GRCh38"]), (r.koref1_start, ORG[r.haplotype]), (r.koref1_end, ORG[r.haplotype]))]
    c0, c1 = max(0, -6 - a, -6 - k0), max(0, b - XE, k1 - XE)
    if b - a > c0 + c1: ribbon(ax, a + c0, b - c1, 1 + s * h, k0 + c0, k1 - c1, Y[r.haplotype] - s * h, "#AEB8C3", .85 * shade(r.block_identity_without_gaps))
CG = {"DRB5": INK2, "DRB3": INK2, "DRB4": HL}
for k, y in Y.items():
    nm, col = {"GRCh38": ("GRCh38", INK), "paternal": ("KOREF1\npaternal", PAT), "maternal": ("KOREF1\nmaternal", MAT)}[k]; ax.plot([-6, XE], [y, y], color=INK2, lw=.8, zorder=2); ax.text(-10, y, nm, ha="right", va="center", fontsize=6.2, fontweight="bold", color=col, linespacing=.95)
    for g, s, e in gene[k]:
        a, b = (s - ORG[k]) / 1e3, (e - ORG[k]) / 1e3
        if a > XE - 8: continue
        b = min(b, XE); ax.add_patch(Rectangle((a, y - h), b - a, 2 * h, fc=CG.get(g, "#8B95A1"), ec="white", lw=.3, zorder=3)); ax.text((a + b) / 2, y - h - .04, g, ha="center", va="top", fontsize=5.6, fontstyle="italic", fontweight="bold" if g in CG else "normal", color=CG.get(g, INK), bbox=dict(fc="white", ec="none", pad=.2, alpha=.7), zorder=5)
a = (32_562_582 - ORG["paternal"]) / 1e3; ax.add_patch(Rectangle((a - 2, -h - .05), 4, 2 * h + .1, fc=HL, ec="white", lw=.3, zorder=4)); ax.text(a, -h - .08, "PRKRAP1", ha="center", va="top", fontsize=6.2, fontstyle="italic", fontweight="bold", color=HL, zorder=5)
k0_, k1_ = (next(q[1] for q in gene["paternal"] if q[0] == "DRB4") - ORG["paternal"]) / 1e3 - 5, (32_563_523 - ORG["paternal"]) / 1e3 + 7; ax.add_patch(Rectangle((k0_, -h - .03), k1_ - k0_, 2 * h + .06, fc=HLL, ec="none", zorder=1))
ax.plot([XE - 50, XE], [2.22, 2.22], color=INK, lw=1); ax.text(XE - 25, 2.26, "50 kb", ha="center", va="bottom", fontsize=5.6); ax.set_xlim(-6, XE + 1); ax.set_ylim(-.38, 2.42)
for j, q in enumerate((.90, .95, 1.0)): ax.add_patch(Rectangle((75 + 34 * j, 2.2), 12, .13, fc="#AEB8C3", alpha=.85 * shade(q), ec="none")); ax.text(89 + 34 * j, 2.265, f"{100 * q:.0f}", va="center", fontsize=5.4, color=INK2)
ax.text(71, 2.265, "Identity (%)", ha="right", va="center", fontsize=5.4, color=INK2)
# ---- G
lab(3.75, 6.20, "G", f"The KOREF1 copy of {GB('PRKRAP1')} keeps an intact frame")
K = tsv("results/prkrap1_copies.tsv"); ax = axi(4.68, 6.44, 2.40, 1.40); ax.axis("off"); NB = 30; cw = 1.0; OF = 33.5; OW = 24.5; NT = {"A": "#3E8E5A", "C": "#2F6DB5", "G": "#D08A1D", "T": "#C8392F"}; n_ref = K.first_105_bases.iloc[0]
NMG = {"PRKRA": f"{GB('PRKRA')}, chr2", "GRCh38 GL000253.2": "GRCh38 alt GL000253", "GRCh38 GL000256.2": "GRCh38 alt GL000256"}
ax.text(NB / 2, .75, "First 30 bases", ha="center", fontsize=5.8, color=INK2); ax.text(OF + OW / 2, .75, "Open reading frame (aa)", ha="center", fontsize=5.8, color=INK2)
for i, r in enumerate(K.itertuples()):
    s = r.first_105_bases; m = re.match(r"(\d+)=2D", r.cigar); col = INK if i == 0 else PAT if i == 1 else INK2
    if m: p = int(m[1]) - (1 if s[0] != "A" else 0); p = 18; s = s[:p] + "--" + s[p:]
    ax.text(-.8, -i, NMG.get(r.copy, r.copy), ha="right", va="center", fontsize=5.7, color=col, fontweight="bold" if i < 2 else "normal", fontstyle="normal")
    for j, b in enumerate(s[:NB]):
        diff = i > 0 and b != n_ref[j]
        ax.add_patch(Rectangle((j, -i - .4), 1, .8, fc=INK2 if diff else (HLL if i == 1 else LG), ec="none")); ax.text(j + .5, -i - .02, "–" if b == "-" else b, ha="center", va="center", fontsize=4.5, color="white" if diff else INK, fontweight="bold" if diff else "normal")
    ax.add_patch(Rectangle((OF, -i - .3), OW, .6, fc=LG, ec="none")); L_ = (r.first_stop_codon - 1) / 313 * OW; ax.add_patch(Rectangle((OF, -i - .3), L_, .6, fc=HL if i == 1 else INK2, ec="none"))
    ax.text(OF + L_ - .6 if i < 2 else OF + L_ + .6, -i - .02, "313" if i < 2 else f"stop at codon {r.first_stop_codon}", ha="right" if i < 2 else "left", va="center", fontsize=5.5, color="white" if i < 2 else INK2, fontweight="bold" if i < 2 else "normal")
ax.set_xlim(0, OF + OW); ax.set_ylim(-6.5, 1.25)
# ---- H
lab(.06, 8.12, "H", "Both genes that CHM13 and the GRCh38 primary assembly lack occur in other genomes")
P = tsv("results/unaligned_models_presence.tsv"); ax = axi(1.45, 8.64, 5.62, .80)
ROWS = [("KOREF1_pat", "Pat."), ("KOREF1_mat", "Mat."), ("CN1_pat", "Pat."), ("CN1_mat", "Mat."), ("YAO_pat", "Pat."), ("YAO_mat", "Mat."), ("HG002_pat", "Pat."), ("HG002_mat", "Mat."), ("I002C_pat", "Pat."), ("I002C_mat", "Mat."), ("CHM13", "Haploid"), ("GRCh38 primary", "Primary"), ("GRCh38 alt GL000253.2", "GL000253"), ("GRCh38 alt GL000256.2", "GL000256"), ("GRCh38 alt GL000254.2", "GL000254")]
GRP = [(0, 1, "KOREF1"), (2, 3, "CN1"), (4, 5, "T2T-YAO"), (6, 7, "HG002"), (8, 9, "I002C"), (10, 10, "T2T-CHM13"), (11, 14, "GRCh38")]; xs, x = [], 0.0
for j in range(15): xs.append(x); x += 1 + (.14 if any(j == b for _, b, _ in GRP) else 0)
COLS = [("HLA-DRB4", "HLA-DRB4", "chr6"), ("G0061361", "PRKRAP1", "chr6:32.56 Mb, paternal"), ("G0037802", "L1-rich gene, 40.7 kb", "chr19:21.80 Mb, maternal")]
for j, (hk, _) in enumerate(ROWS):
    for i, (q, _, _) in enumerate(COLS):
        r = P[(P.haplotype == hk) & (P["query"] == q)]; cov, idn = (float(r.query_coverage.iloc[0]), float(r.identity.iloc[0])) if len(r) else (0, 0); xy = (xs[j] + .03, -i - .44); w = .94
        if q == "G0037802" and " alt " in hk: ax.text(xs[j] + .5, -i, "n/a", ha="center", va="center", fontsize=5.4, color=GREY); continue
        if cov >= .95 and idn == 1 and hk.startswith("KOREF1"): ax.add_patch(Rectangle(xy, w, .88, fc="white", ec=HL, lw=1)); ax.text(xs[j] + .5, -i, "source", ha="center", va="center", fontsize=5.8, color=HL, fontweight="bold")
        elif cov >= .95 and idn >= .98: ax.add_patch(Rectangle(xy, w, .88, fc=INK2 if q == "HLA-DRB4" else HL, ec="none")); ax.text(xs[j] + .5, -i, f"{100 * idn:.1f}", ha="center", va="center", fontsize=5.8, color="white", fontweight="bold")
        elif q == "G0061361" and hk.endswith("GL000254.2"): ax.add_patch(Rectangle(xy, w, .88, fc="white", ec=INK2, hatch="////", lw=.5)); ax.text(xs[j] + .5, -i, "N gap", ha="center", va="center", fontsize=5.4, fontweight="bold", bbox=dict(fc="white", ec="none", pad=.5))
        elif q == "G0037802" and cov > .3: ax.add_patch(Rectangle(xy, w, .88, fc=LG, ec="none")); ax.add_patch(Rectangle(xy, w * cov, .88, fc="#E9CDB9", ec="none")); ax.text(xs[j] + .5, -i, f"{100 * cov:.0f}% of\nlength", ha="center", va="center", fontsize=4.6, color=INK, linespacing=.9)
        else: ax.add_patch(Rectangle(xy, w, .88, fc=LG, ec="none")); ax.text(xs[j] + .5, -i, "absent", ha="center", va="center", fontsize=5.2, color=INK2)
for a, b, g in GRP: ax.plot([xs[a] + .05, xs[b] + .95], [.98, .98], color=INK2, lw=.7, clip_on=False); ax.text((xs[a] + xs[b] + 1) / 2, 1.04, g, ha="center", va="bottom", fontsize=6, fontweight="bold")
for j, (_, l) in enumerate(ROWS): ax.text(xs[j] + .5, .55, l, ha="center", va="bottom", fontsize=5.3 if l[:2] != "GL" else 5.0, color=PAT if l == "Pat." else MAT if l == "Mat." else INK2)
for i, (_, a, b) in enumerate(COLS): ax.text(-.12, -i + (.17 if b else 0), a, ha="right", va="center", fontsize=6, fontweight="bold", fontstyle="italic" if i < 2 else "normal", color=INK if i == 0 else HL); ax.text(-.12, -i - .22, b, ha="right", va="center", fontsize=5.2, color=INK2)
ax.text(-.12, .55, "Identity (%)", ha="right", va="bottom", fontsize=5.6, color=INK2); ax.axis("off"); ax.set_xlim(0, xs[-1] + 1); ax.set_ylim(-2.5, .5)
fig.savefig(OUTP + ".png", dpi=400); fig.savefig(OUTP + ".pdf"); print(OUTP)
