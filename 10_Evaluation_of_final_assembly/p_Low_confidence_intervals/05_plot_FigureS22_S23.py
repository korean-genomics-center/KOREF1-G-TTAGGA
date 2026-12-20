"""Two supplementary figures on the acrocentric short arms.
Figure 14: read support of all ten arms. Figure 18: the three low-confidence intervals in detail (the 31-mers shared between the distal arms are panel A of Figure 20, analyses/44.../07_plot_HiC_arms.py).
Depth = mean depth of a 25-kb window / median depth of 3,000 random 10-kb autosomal windows, per platform and mapping-quality class (01_extract.sh).
Distal arm = telomere to the first rDNA array, for depth and for hap-mers."""
import collections, csv, gzip, re, statistics as st
from pathlib import Path
import numpy as np, matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
A = Path(__file__).resolve().parents[1]; P1 = A.parents[1]; R = P1.parents[1]; W = A / "work"; E = P1 / "supplementary_tables"
ARRAYS = P1 / "analyses/09_OpticalMap_Concordance/results/bionano_refaligner/ntbspqi_legacy_canonical_rdna_arrays.tsv"
FLAG = {"HiFi": "HiFi_1kb_QV20", "ONT": "ONT_10kb_QV15"}; FL = P1 / "analyses/02_Flagger_Secphase_Evaluation/flagger"
NUC = R / "Results/KOREF_Genomics/NucFlag_Minimap2Secphase_HapChr46_Evaluation/summary"
KI = P1 / "docs/revision_R1/ZENODO_KOREF1_release/release/quality_control/known_issues/KOREF1_HAP1.known_issues.bed.gz"      # released track
RED, BLUE, GOLD, RDNA, INK, INK2, GREY, GRID = "#C8392F", "#2F6DB5", "#B8860B", "#DDB9CF", "#1F2328", "#5A6270", "#C9CED6", "#E3E6EB"
FC = {"Err": "#C0392B", "Dup": "#C8960A", "Col": "#6B4FA0"}; DASH = (0, (5, 3))
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": .6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "hatch.linewidth": .6})
rd = lambda p: [l.rstrip("\n").split("\t") for l in (gzip.open(p, "rt") if str(p).endswith("gz") else open(p)) if l.strip() and not l.startswith(("#", "track", "browser"))]
ARR = collections.defaultdict(list)
for r in csv.DictReader(open(ARRAYS), delimiter="\t"): ARR[f"{r['chrom']}_{'Hap1' if r['hap'] == 'hap1' else 'Hap2'}"].append((int(r["start_bp"]), int(r["end_bp"])))
for v in ARR.values(): v.sort()
LC = collections.defaultdict(list); CALL = collections.defaultdict(list)
for r in rd(KI):
    if r[3] in ("low_kmer_support", "terminal_low_read_support"): continue      # k-mer entries, not calls
    (LC if r[3] == "low_confidence_placement" else CALL)[r[0] + "_Hap1"].append((int(r[1]), int(r[2])))
assert sum(e - s for v in LC.values() for s, e in v) == 5201183, LC
DEP = {}
for p in ("ont", "hifi"):
    for q in (0, 20):
        base = st.median(int(r[3]) / (int(r[2]) - int(r[1])) for r in rd(W / f"{p}.random10k.q{q}.tsv")); print(p, q, "haploid depth %.1f" % base)
        for c, s, e, v in rd(W / f"{p}.win25k.q{q}.tsv"): DEP.setdefault((p, q, c), []).append((int(s), int(e), int(v) / (int(e) - int(s)) / base))
SPAN = {(c, int(x), p): int(n) for c, x, _, p, q, n in rd(W / "spanning.tsv") if q == "q20"}
HM = collections.defaultdict(list)
for h in ("pat", "mat"):
    for l in open(W / f"{h}.hapmers.bed"):
        t = l.split("\t", 2); m = re.match(r"(.+):(\d+)-", t[0]); HM[m[1], h].append(int(m[2]) - 1 + int(t[1]))
ORDER = [f"chr{n}_{h}" for h in ("Hap1", "Hap2") for n in (13, 14, 15, 21, 22)]; nm = lambda c: ("Paternal " if c.endswith("1") else "Maternal ") + c.split("_")[0]

def shade(ax, c):
    for s, e in LC.get(c, []): ax.axvspan(s / 1e6, e / 1e6, color=GOLD, alpha=.16, lw=0, zorder=0)
    for s, e in ARR[c]: ax.axvspan(s / 1e6, e / 1e6, color=RDNA, alpha=.55, lw=0, zorder=0)
def depth(ax, c, p, end, top):
    for q in (0, 20):
        d = [w for w in DEP[p, q, c] if w[1] <= end]; x = [w[0] / 1e6 for w in d] + [d[-1][1] / 1e6]; y = np.clip([w[2] for w in d], 0, top)
        ax.stairs(y, x, fill=True, color=GREY, lw=0, zorder=1) if q == 0 else ax.stairs(y, x, color=INK, lw=.7, baseline=None, zorder=3)
    ax.plot([0, end / 1e6], [1, 1], color=INK2, lw=.6, ls=DASH, zorder=2); ax.set_ylim(0, top); ax.set_yticks([0, 1, 2]); ax.spines[["top", "right"]].set_visible(False)
HD = [Patch(color=GREY, label="All alignments"), Line2D([], [], color=INK, lw=.9, label="Uniquely placed (MAPQ ≥ 20)"), Line2D([], [], color=INK2, lw=.7, ls=DASH, label="Haploid depth"),
      Patch(color=RDNA, alpha=.75, label="rDNA array"), Patch(color=GOLD, alpha=.3, label="Low-confidence interval")]
def save(fig, n):
    for d in (A / "results/figures", E):
        for x in ("png", "pdf"): fig.savefig(d / f"FigureS{n}_new.{x}", dpi=600 if x == "png" else None)
    plt.close(fig)
lab = lambda fig, x, y, l, t: (fig.text(x, y, l, fontsize=10, fontweight="bold", va="top"), fig.text(x + .03, y - .002, t, fontsize=8, fontweight="bold", va="top"))

# ---------------------------------------------------------------- Figure 14
# Shared data loading only. Figure 14 (article Figure 14) is drawn by 08_plot_short_arms.py, Figure 18 (article Figure 18) by 07_plot_low_confidence.py (2026-12-16).
