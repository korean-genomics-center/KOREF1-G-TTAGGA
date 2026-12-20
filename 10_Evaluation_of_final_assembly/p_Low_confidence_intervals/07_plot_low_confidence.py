"""Figure 18 (article numbering): what limits the three low-confidence intervals and what is supported.
Reuses data loading of 05_plot_FigureS22_S23.py (its Figure S23 part is replaced by this script).
Read-support row, 25-kb windows, ONT: uniquely placed depth >= 0.5 -> placed; all alignments < 0.25 -> few reads; otherwise -> reads fit more than one place."""
import sys
from pathlib import Path
H0 = Path(__file__).resolve().parent
src = (H0 / "05_plot_FigureS22_S23.py").read_text().split("# ---------------------------------------------------------------- Figure 14")[0]
exec(compile(src.replace("__file__", repr(str(H0 / "05_plot_FigureS22_S23.py"))), "05", "exec"))
OUTS = [Path(p) for p in sys.argv[1:]] or [A / "results/figures", E]
PLACED, MULTI, FEW, OWN = "#1F6F78", "#F0A04B", "#FFFFFF", "#1F2328"
FC = {"Err": "#C2185B", "Dup": "#8A5A2B", "Col": "#6B4FA0"}
OWNK = collections.defaultdict(list)
for r in rd(W / "single_copy31.bed"): OWNK[r[0].split(":")[0]].append((int(r[1]), int(r[2])))
TXT = {"chr13_Hap1": ("1.86 Mb has no sequence of its own: it is nearly identical to paternal chr15, so reads fit both.",
                      "From 3.0 Mb onward, uniquely placed reads support every window."),
       "chr15_Hap1": ("1.29 Mb has no sequence of its own: it is nearly identical to paternal chr13, so reads fit both.",
                      "Uniquely placed reads support most of the rest of the interval and cross both edges of the rDNA array."),
       "chr22_Hap1": ("217 kb next to the first rDNA array has few reads of any kind (ONT, 0.13× haploid depth).",
                      "Uniquely placed reads support the adjacent sequence on both sides.")}
STRETCH = {"chr13_Hap1": (263519, 2124151), "chr15_Hap1": (479676, 1773722), "chr22_Hap1": (4228109, 4445000)}
GAPC = "#A9CCE8"; GAPS = collections.defaultdict(list)      # gaps of the draft assembly and the strategy that closed them (analysis 45), final coordinates
HOW = {"terminal end restored by local assembly": "by local assembly", "unplaced scaffold": "with an unplaced scaffold", "contig chaining": "by contig chaining", "binned HiFi re-assembly (Flye)": "by re-assembly"}
for g in csv.DictReader(open(P1 / "analyses/45_GapClosing_Ledger/results/gap_ledger.tsv"), delimiter="\t"):
    if g["final_seq"] in LC: GAPS[g["final_seq"]].append((int(g["final_start"]) - 1, int(g["final_end"]), HOW[g["strategy_class"]]))
print(dict(GAPS))
H = 8.8; fig = plt.figure(figsize=(7.1, H)); X0, WD = .135, .85
def state(c, end):
    a = {w[0]: w for w in DEP["ont", 0, c]}; out = []
    for s, e, u in DEP["ont", 20, c]:
        if s >= end: break
        k = "P" if u >= .5 else "F" if a[s][2] < .25 else "M"
        if out and out[-1][2] == k: out[-1][1] = min(e, end)
        else: out.append([s, min(e, end), k])
    return out
def locus(top, l, c):
    end = ARR[c][-1][1] + 1e6; xm = end / 1e6; y = top
    fig.text(.01, top, l, fontsize=10, fontweight="bold", va="top"); fig.text(.04, top - .002, f"{nm(c)} short arm", fontsize=8, fontweight="bold", va="top")
    for k, (h, t, col) in enumerate((("Problem", TXT[c][0], "#B4530A"), ("Clear", TXT[c][1], PLACED))):
        yy = top - .0195 - k * .0135; fig.text(.04, yy, h, fontsize=7, fontweight="bold", color=col, va="top"); fig.text(X0 - .027, yy, t, fontsize=7, va="top")
    y = top - .0700
    def axs(h, g=.0055):
        nonlocal y
        y -= h + g; ax = fig.add_axes([X0, y, WD, h]); ax.set_xlim(0, xm); return ax
    def back(ax):
        for s, e in ARR[c]: ax.axvspan(s / 1e6, e / 1e6, color=RDNA, alpha=.45, lw=0, zorder=0)
        for s, e in LC[c]:
            for x in (s, e): ax.axvline(x / 1e6, color=INK, lw=.7, ls=(0, (2, 2)), zorder=6)
    name = lambda ax, t: ax.set_ylabel(t, fontsize=6.5, rotation=0, ha="right", va="center", labelpad=3)
    # verdict row
    ax = axs(.0165, 0); ax.set_ylim(0, 1); ax.set_yticks([]); ax.set_xticks([])
    for s, e, k in state(c, end): ax.add_patch(Rectangle((s / 1e6, 0), (e - s) / 1e6, 1, fc={"P": PLACED, "M": MULTI, "F": FEW}[k], ec=INK2 if k == "F" else "none", lw=.4 if k == "F" else 0, hatch="//////" if k == "F" else None, zorder=2))
    name(ax, "Read support"); ax.yaxis.label.set_fontweight("bold")
    for s, e in LC[c]:
        ax.plot([s / 1e6, e / 1e6], [1.35, 1.35], color=INK, lw=1.4, clip_on=False, solid_capstyle="butt")
        x, ha = ((s + e) / 2e6, "center"); ax.text(x, 1.48, "Low-confidence interval", ha=ha, va="bottom", fontsize=6.5, fontweight="bold")
    for s, e in ARR[c]:          # arrays are compressed (Figure 13), so read support is not rated there
        ax.add_patch(Rectangle((s / 1e6, 0), (e - s) / 1e6, 1, fc=RDNA, ec="none", zorder=3)); ax.text((s + e) / 2e6, .47, "rDNA", ha="center", va="center", fontsize=6.3 if e - s > 3e5 else 5.6, color="#6B2F57", zorder=4)
    # gaps of the draft that were closed
    ax = axs(.0140); ax.set_ylim(0, 1); ax.set_yticks([]); ax.set_xticks([]); name(ax, "Closed gaps"); ax.yaxis.label.set_fontweight("bold")
    for s, e, how in GAPS[c]:
        if s >= end: continue
        ax.add_patch(Rectangle((s / 1e6, 0), (e - s) / 1e6, 1, fc=GAPC, ec="none", zorder=2)); t = f"{(e - s) / 1e6:.2f} Mb closed {how}"
        if e - s > 1e6: ax.text((s + e) / 2e6, .46, t, ha="center", va="center", fontsize=6.3, zorder=4)
        else: ax.text(e / 1e6 + xm * .006, .46, t, ha="left", va="center", fontsize=6.3, zorder=4)
    # sequence found only here
    ax = axs(.0150); back(ax); ax.set_ylim(0, 1); ax.set_yticks([]); ax.set_xticks([]); name(ax, "Unique 31-mers")
    ax.vlines([((s + e) / 2) / 1e6 for s, e in OWNK[c] if s < end], 0, 1, color=OWN, lw=.18, zorder=3)
    # depth
    for k, p in enumerate(("ont", "hifi")):
        ax = axs(.0380, .0145 if not k else .0060); back(ax)
        for q, col, z in ((0, MULTI, 1), (20, PLACED, 2)):
            d = [w for w in DEP[p, q, c] if w[1] <= end]; ax.stairs(np.clip([w[2] for w in d], 0, 2.6), [w[0] / 1e6 for w in d] + [d[-1][1] / 1e6], fill=True, color=col, lw=0, zorder=z)
        ax.plot([0, xm], [1, 1], color=INK, lw=.6, ls=DASH, zorder=4); ax.set_ylim(0, 2.6); ax.set_yticks([0, 1, 2]); ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticklabels([]); ax.tick_params(labelsize=6); name(ax, ("ONT", "HiFi")[k] + "\ndepth"); ax.yaxis.labelpad = 9
        if k: continue
        for x in sorted(x for a in ARR[c] for x in a):
            n = SPAN[c, x, "ont"]; dx = {4228109: -.09}.get(x, 0)
            ax.text(x / 1e6 + dx, 2.68, f"{n} reads" if x == ARR[c][0][0] else n, ha="center" if x != ARR[c][0][0] else "right", va="bottom", fontsize=6.3, color="#B4530A" if n < 5 else INK, fontweight="bold" if n < 5 else "normal")
    # hap-mers
    ax = axs(.0250); back(ax); b = np.arange(0, end + 5e4, 5e4)
    for h, col, s in (("pat", RED, 1), ("mat", BLUE, -1)): ax.bar(b[:-1] / 1e6, s * np.clip(np.histogram(HM[c, h], b)[0], 0, 520), .045, align="edge", color=col, lw=0, zorder=2)
    ax.axhline(0, color=INK2, lw=.5); ax.set_ylim(-520, 520); ax.set_yticks([-400, 0, 400], ["400", "0", "400"]); ax.tick_params(labelsize=6); ax.set_xticklabels([]); ax.spines[["top", "right"]].set_visible(False); name(ax, "Hap-mers\nper 50 kb")
    # calls
    ax = axs(.0350); back(ax)
    for i, p in enumerate(("HiFi", "ONT")):
        for r in rd(FL / FLAG[p] / "final_flagger_prediction.bed"):
            if r[0] == c and r[3] in FC and int(r[1]) < end: ax.add_patch(Rectangle((int(r[1]) / 1e6, 2 - i - .34), max((int(r[2]) - int(r[1])) / 1e6, xm * .0012), .68, fc=FC[r[3]], ec="none", zorder=2))
    for s, e in CALL[c]:
        if s < end: ax.add_patch(Rectangle((s / 1e6, -.34), max((e - s) / 1e6, xm * .0012), .68, fc=INK, ec="none", zorder=2))
    ax.set_ylim(-.6, 2.6); ax.set_yticks(range(3), ["Two or more tools", "Flagger, ONT", "Flagger, HiFi"], fontsize=6); ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=6); ax.spines[["top", "right"]].set_visible(False); ax.annotate("Mb", (0, 0), xytext=(-14, -5.2), textcoords="offset points", xycoords="axes fraction", ha="right", va="top", fontsize=6.5, color=INK2)
kw = dict(frameon=False, handlelength=1.4, columnspacing=1.5, borderaxespad=0, handletextpad=.5)
fig.legend(handles=[Patch(color=PLACED, label="Uniquely placed reads"), Patch(color=MULTI, label="Reads that fit more than one place"), Patch(fc=FEW, ec=INK2, hatch="//////", lw=.4, label="Few reads"), Line2D([], [], color=INK, lw=.7, ls=DASH, label="Haploid depth"), Patch(color=RDNA, alpha=.75, label="rDNA array"), Patch(color=GAPC, label="Closed gap")],
           loc="upper left", bbox_to_anchor=(.04, .997), ncol=6, fontsize=6.6, **kw)
for top, l, c in ((.970, "A", "chr13_Hap1"), (.652, "B", "chr15_Hap1"), (.334, "C", "chr22_Hap1")): locus(top, l, c)
fig.legend(handles=[Patch(color=k, label=t) for k, t in ((RED, "Paternal hap-mers"), (BLUE, "Maternal hap-mers"), (FC["Dup"], "Duplicated"), (FC["Err"], "Erroneous"), (FC["Col"], "Collapsed"), (INK, "Called by two or more of four tools"))], loc="lower left", bbox_to_anchor=(.04, .004), ncol=6, fontsize=6.5, **kw)
for d in OUTS:
    for x in ("png", "pdf"): fig.savefig(d / f"FigureS23_new.{x}", dpi=600 if x == "png" else None)
