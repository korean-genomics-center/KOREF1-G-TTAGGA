"""Panels F-H of article Figure 8 (working Figure 2): satellite copy number, and CRAQ quality by sequence class.
Data loading and panel F come from manuscript/figures/assembly_integrity/plot_integrity_combined.py (unchanged). New here, 2026-12-15:
- G and H also show the CpG and repeat classes, so that the submitted draft figure S15 (CRAQ by class) is no longer needed.
- H uses merged elements in numerator and denominator (column errfree_feat_pct). The submitted panel divided the merged elements that overlap an
  error by the number of unmerged elements (one per transcript), which made the four gene rows look better than they are (exon, paternal: 99.998 instead of 99.983%).
- F uses the satellite sequence that VerityMap tested (region.bed, 159.8 and 152.6 Mb, as in article Figure 17; 2026-12-20). The submitted panel joined arrays less than 50 kb apart and counted the sequence between them (163.5 and 155.5 Mb)."""
import csv, math, sys
from pathlib import Path
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
import plot_integrity_combined as P
for h in (1, 2):      # panel F: tested satellite only, without the gaps between arrays
    iv = {}; P.satbp[h].clear()
    for l in open(f"{P.RA}/Hap{h}/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta.rm.cenSat.bed"):
        x = l.rstrip().split("\t"); g = P.FAM2GRP.get(x[3].split("(")[0].split("_")[0]) if len(x) > 3 else None
        if g: iv.setdefault((g, x[0]), []).append((int(x[1]), int(x[2])))
    for (g, _), v in iv.items(): P.satbp[h][g] += sum(b - a for a, b in P.merge(v))
    P.tot_sat[h] = sum(P.satbp[h].values()); P.concord[h] = 100 * (1 - P.tot_flag[h] / P.tot_sat[h]); t = sum(int(x[2]) - int(x[1]) for x in map(str.split, open(f"{P.VM}/censat_hap{h}/region.bed"))); assert abs(P.tot_sat[h] - t) < 1e4, (P.tot_sat[h], t)
FR = Path(P.FR); PAT, MAT, GREY = P.PAT, P.MAT, P.GREY
CTCF = P.AQIKEYS["CTCF_CA_TF"]
GROUPS = [("Gene", [("CDS", "CDS"), ("exon", "Exon"), ("intron", "Intron"), ("UTR", "UTR")]),
          ("cCRE", [("PLS", "Promoter"), ("pELS", "Proximal enhancer"), ("dELS", "Distal enhancer"), ("CTCF_CA_TF", "CTCF")]),
          ("CpG", [("CpG_island", "Island"), ("CpG_shore", "Shore"), ("CpG_shelf", "Shelf")]),
          ("Repeat", [(k, k) for k in ("SINE", "LINE", "LTR", "DNA")])]
keys = lambda k: CTCF if k == "CTCF_CA_TF" else [k]
ROW = {}
for f in ("facet_integrity.tsv", "cpg_subgroups.tsv"):
    for r in csv.DictReader(open(FR / f), delimiter="\t"): ROW[r["hap"], r["subclass"]] = r      # the CpG table comes last: merged islands, shores, shelves

def aqi(hap, k):
    v = [P.AQI[hap, s] for s in keys(k)]; return sum(m * b for m, b in v) / sum(b for _, b in v)

def errfree(hap, k):
    """% of merged elements without an overlapping CRAQ error; a pooled class weights its parts by their number of elements (cCREs hardly overlap)"""
    v = [(float(ROW[hap, s]["errfree_feat_pct"]), int(ROW[hap, s]["n_feat"])) for s in keys(k)]; return sum(p * n for p, n in v) / sum(n for _, n in v)

VAL = {(h, k): (aqi(h, k), errfree(h, k)) for h in ("hap1", "hap2") for _, rows in GROUPS for k, _ in rows}
X = lambda v: -math.log10(max(100 - v, 1e-4))

def draw(fig, cell, letters=("F", "G", "H")):
    inner = GridSpecFromSubplotSpec(1, 3, subplot_spec=cell, width_ratios=[1.45, 1.30, 3.40], wspace=0)
    left = inner[0, 0].subgridspec(2, 1, height_ratios=[1.35, 8], hspace=.10); axM, axS = fig.add_subplot(left[0]), fig.add_subplot(left[1]); lw = lambda a: [s.set_linewidth(.6) for s in a.spines.values()]
    top = 180
    for h, y, c in ((1, 1, PAT), (2, 0, MAT)):
        v = P.tot_sat[h] / 1e6; axM.barh(y, v, height=.7, color=P.LGREY, edgecolor=".5", linewidth=.4, zorder=2)
        axM.text(top * .03, y, f"{P.concord[h]:.1f}%", ha="left", va="center", fontsize=P.FS_ANNOT, color=c, fontweight="bold", zorder=4); axM.text(v + top * .03, y, f"{v:.0f} Mb", ha="left", va="center", fontsize=P.FS_ANNOT, color=".45")
    axM.set_xlim(0, top * 1.24); axM.set_ylim(-.75, 1.75); axM.set_yticks([1, 0], ["Paternal", "Maternal"], fontsize=P.FS_TICK); axM.set_xticks([]); lw(axM)
    for x in (96, 98): axS.axvline(x, color="#EEEEEE", lw=.5, ls="--", zorder=0)
    for i, g in enumerate(P.SORDER):
        for h, c, o in ((1, PAT, .20), (2, MAT, -.20)): axS.barh(-i + o, max(P.gconc(h, g) - 94, .04), left=94, height=.34, color=c, edgecolor="white", linewidth=.3, zorder=3)
        axS.text(93.8, -i, P.SLAB[g], ha="right", va="center", fontsize=P.FS_TICK)
    axS.set_xlim(94, 100.5); axS.set_xticks([94, 96, 98, 100]); axS.tick_params(axis="x", labelsize=P.FS_TICK); axS.set_ylim(-3.6, .6); axS.set_yticks([]); lw(axS); axS.set_xlabel("Concordant Copy Number\n(% of Satellite bp)", fontsize=P.FS_LABEL - 1, labelpad=2)
    g = inner[0, 2].subgridspec(len(GROUPS), 2, height_ratios=[len(r) for _, r in GROUPS], hspace=.13, wspace=.10); first = None
    for i, (name, rows) in enumerate(GROUPS):
        n = len(rows); axg, axh = fig.add_subplot(g[i, 0]), fig.add_subplot(g[i, 1]); last = i == len(GROUPS) - 1; first = first or (axg, axh)
        for x in (98, 99): axg.axvline(x, color="#E6E6E6", lw=.5, ls="--", zorder=0)
        for x in (99.99, 99.999): axh.axvline(X(x), color="#E6E6E6", lw=.5, ls="--", zorder=0)
        for j, (k, lab) in enumerate(rows):
            for ax, q, f in ((axg, 0, float), (axh, 1, X)):
                a, b = (f(VAL[h, k][q]) for h in ("hap1", "hap2")); ax.plot([a, b], [-j, -j], color=GREY, lw=.8, zorder=1); P._dot(ax, b, -j, MAT, 0); P._dot(ax, a, -j, PAT, 1)
            axg.text(-.04, -j, lab, transform=axg.get_yaxis_transform(), ha="right", va="center", fontsize=P.FS_TICK)
        for ax, lim, t, l, xl in ((axg, (97, 100.15), [97, 98, 99, 100], ["97", "98", "99", "100"], "Mean Regional AQI\n(0–100)"), (axh, (X(99.9), 4.15), [X(99.9), X(99.99), X(99.999), 4], ["99.9", "99.99", "99.999", "100"], "Elements without\na CRAQ Error (%)")):
            ax.set_xlim(*lim); ax.set_xticks(t, l if last else [], fontsize=P.FS_TICK); ax.set_ylim(-n + .45, .55); ax.set_yticks([]); lw(ax)
            if last: ax.set_xlabel(xl, fontsize=P.FS_LABEL - 1, labelpad=2)
        tr = axg.get_yaxis_transform(); xb, tk, y1, y0 = -.50, .04, .5, -n + .5
        for xs, ys in (([xb, xb], [y0, y1]), ([xb, xb + tk], [y1, y1]), ([xb, xb + tk], [y0, y0])): axg.plot(xs, ys, color="black", lw=.9, transform=tr, clip_on=False)
        axg.text(xb - .03, (y1 + y0) / 2, name, transform=tr, ha="right", va="center", fontsize=P.FS_TITLE - .5, fontweight="bold")
    fig.canvas.draw(); w = first[0].get_position().width
    for a, l, d in ((axM, letters[0], 0), (first[0], letters[1], -.68 * w), (first[1], letters[2], 0)): P.add_panel_label(fig, a, l, dx=d - .0175 * (d == 0), dy=.012)
    bb = cell.get_position(fig); h = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=5, markeredgecolor="white", label=t) for c, t in ((PAT, "Paternal (hap1)"), (MAT, "Maternal (hap2)"))]
    fig.legend(handles=h, loc="upper center", ncol=2, fontsize=P.FS_LEGEND, frameon=True, framealpha=.9, edgecolor="#CCCCCC", fancybox=False, bbox_to_anchor=((bb.x0 + bb.x1) / 2, bb.y0 - .038), handletextpad=.4, columnspacing=1.4).get_frame().set_linewidth(.6)

out = Path(__file__).resolve().parent.parent / "results/tables/craq_by_sequence_class.tsv"
with open(out, "w") as f:
    f.write("group\tclass\tmean_regional_AQI_paternal\tmean_regional_AQI_maternal\telements_without_CRAQ_error_pct_paternal\telements_without_CRAQ_error_pct_maternal\n")
    for g, rows in GROUPS:
        for k, l in rows: f.write(f"{g}\t{l}\t{VAL['hap1', k][0]:.3f}\t{VAL['hap2', k][0]:.3f}\t{VAL['hap1', k][1]:.5f}\t{VAL['hap2', k][1]:.5f}\n")
