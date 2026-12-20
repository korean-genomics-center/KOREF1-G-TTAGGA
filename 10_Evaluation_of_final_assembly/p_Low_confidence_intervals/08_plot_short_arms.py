"""Figure 14 (article numbering): eight of ten acrocentric short arms are supported by uniquely placed reads distal to the rDNA, two are not.
Reuses data loading of 05_plot_FigureS22_S23.py; colors as in Figure 18 (07_plot_low_confidence.py). Writes the per-arm table as well."""
import sys
from pathlib import Path
H0 = Path(__file__).resolve().parent
src = (H0 / "05_plot_FigureS22_S23.py").read_text().split("# ---------------------------------------------------------------- Figure 14")[0]
exec(compile(src.replace("__file__", repr(str(H0 / "05_plot_FigureS22_S23.py"))), "05", "exec"))
OUTS = [Path(p) for p in sys.argv[1:]] or [A / "results/figures", E]
PLACED, MULTI, WARN = "#1F6F78", "#F0A04B", "#B4530A"
T = {}
for c in ORDER:      # distal arm = telomere to the first rDNA array
    a = ARR[c][0][0]; v = {(p, q): float(np.median([w[2] for w in DEP[p, q, c] if w[1] <= a])) for p in ("ont", "hifi") for q in (0, 20)}; n = {h: sum(x < a for x in HM[c, h]) for h in ("pat", "mat")}
    T[c] = (a, v, n, n["pat" if c.endswith("1") else "mat"] / sum(n.values()))
GOOD = [c for c in ORDER if T[c][1]["ont", 20] >= .5 and T[c][1]["hifi", 20] >= .5]; BAD = [c for c in ORDER if c not in GOOD]
assert len(GOOD) == 8 and BAD == ["chr13_Hap1", "chr15_Hap1"]
H = 7.7; fig = plt.figure(figsize=(7.1, H)); XM = 8.5; TX, TWD, BX, BW, PX = (.098, .402), .280, .732, .172, .953
kw = dict(frameon=False, handlelength=1.4, columnspacing=1.6, borderaxespad=0, handletextpad=.5)
fig.legend(handles=[Patch(color=PLACED, label="Uniquely placed reads"), Patch(color=MULTI, label="Reads that fit more than one place"), Line2D([], [], color=INK, lw=.7, ls=DASH, label="Haploid depth"), Patch(color=RDNA, alpha=.75, label="rDNA array"), Line2D([], [], color=INK, lw=1.6, label="Low-confidence interval")], loc="upper left", bbox_to_anchor=(.008, .996), ncol=5, fontsize=6.8, **kw)
ct = lambda x, y, t, **k: fig.text(x, y, t, ha="center", **k)
for j in (0, 1): ct(TX[j] + TWD / 2, .9385, ("ONT depth", "HiFi depth")[j], va="bottom", fontsize=7.5, fontweight="bold")
ct(BX + BW / 2, .9385, "Median depth,\ndistal to the rDNA", va="bottom", fontsize=7, fontweight="bold"); ct(PX, .9385, "Hap-mers,\nown parent", va="bottom", fontsize=7, fontweight="bold")
def row(c, y, hh, last):
    a, v, n, ex = T[c]; end = ARR[c][-1][1] + 1.5e6; bad = c in BAD
    fig.text(.010, y + .007, nm(c).split()[1], fontsize=7.6, fontweight="bold", va="center"); fig.text(.010, y - .0090, nm(c).split()[0].lower(), fontsize=6.6, va="center", color=RED if c.endswith("1") else BLUE)
    for j, p in enumerate(("ont", "hifi")):
        ax = fig.add_axes([TX[j], y - hh / 2, TWD, hh], facecolor="none")
        for s, e in ARR[c]: ax.axvspan(s / 1e6, e / 1e6, color=RDNA, alpha=.55, lw=0, zorder=0)
        for q, col, z in ((0, MULTI, 1), (20, PLACED, 2)):
            for far in (0, 1):      # sequence from the first array onward is drawn pale
                d = [w for w in DEP[p, q, c] if w[1] <= end and (w[0] >= a) == bool(far)]
                ax.stairs(np.clip([w[2] for w in d], 0, 2.4), [w[0] / 1e6 for w in d] + [d[-1][1] / 1e6], fill=True, color=mpl.colors.to_rgb(col) if not far else tuple(1 - .38 * (1 - np.array(mpl.colors.to_rgb(col)))), lw=0, zorder=z)
        ax.plot([0, end / 1e6], [1, 1], color=INK, lw=.6, ls=DASH, zorder=4)
        for s, e in LC.get(c, []): ax.plot([s / 1e6, e / 1e6], [2.4, 2.4], color=INK, lw=1.6, solid_capstyle="butt", clip_on=False, zorder=6)
        ax.set_ylim(0, 2.4); ax.set_yticks([0, 1, 2]); ax.spines[["top", "right"]].set_visible(False); ax.set_xlim(0, XM); ax.tick_params(labelsize=6); ax.set_xticks(range(0, 9, 2)); ax.spines["bottom"].set_bounds(0, XM)
        for s, e in ARR[c]:
            for x, ha, dx in ((s, "right", -.02), (e, "left", .02)):
                k = SPAN[c, x, p]; ax.text(x / 1e6 + dx, 2.55, k, ha=ha, va="bottom", fontsize=5.8, color=WARN if k < 5 else INK2, fontweight="bold" if k < 5 else "normal")
        if last: ax.set_xlabel("Distance from the short-arm telomere (Mb)", fontsize=6.8, labelpad=2)
        else: ax.set_xticklabels([])
    ax = fig.add_axes([BX, y - hh / 2, BW, hh], facecolor="none"); ax.set_xlim(0, 1.62); ax.set_ylim(-.65, 1.65); ax.axis("off"); ax.plot([1, 1], [-.6, 1.6], color=INK, lw=.6, ls=DASH, zorder=4)
    for i, p in ((1, "ont"), (0, "hifi")):
        u, al = v[p, 20], v[p, 0]
        if bad: ax.barh(i, al, color=MULTI, height=.74, lw=0, zorder=1)
        ax.barh(i, u, color=PLACED, height=.74, lw=0, zorder=2)
        ax.text(-.04, i, ("HiFi", "ONT")[i], ha="right", va="center", fontsize=5.8, color=INK2)
        ax.text(1.31, i, f"{u:.2f}", ha="left", va="center", fontsize=7.4 if bad else 6.8, color=WARN if bad else PLACED, fontweight="bold")
    ct(PX, y, f"{100 * ex:.1f}%", va="center", fontsize=7.2 if ex < .9 else 6.8, color=WARN if ex < .9 else INK, fontweight="bold" if ex < .9 else "normal")
def band(y, col, head, text, y1):
    fig.add_artist(Rectangle((0, y1), 1, y + .0105 - y1, transform=fig.transFigure, fc=col, alpha=.07, ec="none", zorder=-6)); fig.add_artist(Rectangle((0, y - .0105), 1, .021, transform=fig.transFigure, fc=col, ec="none", zorder=-5))
    fig.text(.010, y - .0005, head, fontsize=7.8, fontweight="bold", color="white", va="center"); fig.text(.205 if col == PLACED else .345, y - .0005, text, fontsize=7.3, color="white", va="center")
hh, st_ = .0450, .0815; y = .9170
band(y, PLACED, "Supported: 8 of 10", "Uniquely placed reads cover the sequence distal to the rDNA at close to haploid depth.", y - .0105 - 8 * st_ - .004)
y0 = y - .0105 - .0500
for i, c in enumerate(GOOD): row(c, y0 - i * st_, hh, False)
y = y - .0105 - 8 * st_ - .004 - .0180
band(y, WARN, "Reduced unique-read support: 2 of 10", "The two arms share nearly the same sequence, and reads from it fit both.", y - .0105 - 2 * st_ - .030)
y0 = y - .0105 - .0500
for i, c in enumerate(BAD): row(c, y0 - i * st_, hh, i == 1)
for d in OUTS:
    for x in ("png", "pdf"): fig.savefig(d / f"FigureS22_new.{x}", dpi=600 if x == "png" else None, bbox_inches=mpl.transforms.Bbox([[0, .025 * H], [7.1, H]]))
if len(sys.argv) == 1:
    with open(A / "results/tables/distal_arm_summary_FigureS22.tsv", "w") as f:
        f.write("arm\tdistal_arm_bp\tONT_all\tONT_unique\tHiFi_all\tHiFi_unique\tpaternal_hapmers\tmaternal_hapmers\texpected_parent_percent\n")
        for c in ORDER:
            a, v, n, ex = T[c]; f.write("\t".join(map(str, [nm(c), a, *(f"{v[k]:.3f}" for k in (("ont", 0), ("ont", 20), ("hifi", 0), ("hifi", 20))), n["pat"], n["mat"], f"{100 * ex:.2f}"])) + "\n")
