"""Figure 20 (article numbering): the distal acrocentric short arms (telomere to the first rDNA array).
A 31-mers shared between the distal arms; B Hi-C contacts along each arm (PBMC 2024, 250-kb bins); C virtual 4C of each arm along the ten acrocentric chromosomes
(PBMC 2024 and lymphoblastoid cell line 2019, 2-Mb bins); D share of contacts with the assembled chromosome and the other chromosome contacted most, KOREF1-G-TTAGGA and HG002 Q100 v1.1
(same procedure, results/hg002_distal_partner.tsv from 09_hg002_validation.sh and 10_hg002_table.py). Replaces the second figure of 07_plot_HiC_arms.py (2026-12-17).
usage: 11_plot_distal_arms_message.py [out prefix]  (default: results/Figure20_distal_arms.{png,pdf})"""
import collections, sys
from pathlib import Path
F = Path(__file__).resolve().parent / "04_diploid_table.py"; g = {"__file__": str(F)}; OUTP = sys.argv[1] if len(sys.argv) > 1 else None; sys.argv = ["x"]; exec(F.read_text().split("ARMS = [")[0], g)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
from matplotlib.lines import Line2D
PAT, MAT = "#C8392F", "#2F6DB5"; INK, INK2, GREY, LG = "#1F2328", "#5A6270", "#B4BAC3", "#E9ECF0"; OWN, OTH, UND = "#1F6F78", "#B4530A", "#B4BAC3"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.linewidth": .6, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
A = g["A"]; S = g["S"]; full = lambda s: s.replace("pat ", "Paternal ").replace("mat ", "Maternal ")
K = {}; KA = {t: collections.defaultdict(lambda: collections.defaultdict(list)) for t in ("work", "work2019")}
for tag in ("work", "work2019"):
    g["W"] = A / tag; r1, r2 = g["load"](1, 20), g["load"](2, 20); k = collections.defaultdict(lambda: collections.defaultdict(list)); seen = set()
    for x in r1.keys() & r2.keys():
        a, b = r1[x], r2[x]; t = tuple(sorted((a, b)))
        if t in seen: continue
        seen.add(t)
        for u, v in ((a, b), (b, a)):
            s = g["seg"](*u)
            if s and v[1] > S[v[0]][-1][0]: k[s][g["name"](v[0])].append(v[1]); KA[tag][s][g["name"](v[0])].append(u[1])
    K[tag] = k
n = lambda r, tag: sum(map(len, K[tag][r].values()))
C5 = ["chr13", "chr14", "chr15", "chr21", "chr22"]; OUT = []
ARM = [f"{h} {c}" for h in ("pat", "mat") for c in C5]; RW = [a + " distal" for a in ARM]; LBL = [("P" if a[0] == "p" else "M") + a.split("chr")[1] for a in ARM]
NOK = {r: n(r, "work") > 10 for r in RW}
fig = plt.figure(figsize=(7.2, 8.6)); lab = lambda x, y, s, t: (fig.text(x, y, s, fontsize=10, fontweight="bold", va="top"), fig.text(x + .028, y - .003, t, fontsize=7.2, fontweight="bold", va="top"))
from matplotlib.colors import PowerNorm
HL = "#B4530A"; SH = "#E3E6EA"
# ---- A 31-mers shared between the distal arms
KM = [l.rstrip("\n").split("\t") for l in open(A.parents[0] / "21_rDNA_CopyNumber/results/chr13_chr22_check/segment_kmer_containment.tsv")]; D = {x[0]: dict(zip(KM[0][1:], map(float, x[1:]))) for x in KM[1:]}
NM = [f"{x}_distal" for x in LBL]; M = np.array([[100 * D[a][b] for b in NM] for a in NM])
ax = fig.add_axes([.135, .715, .40, .24]); nk = PowerNorm(1.5, 40, 100); ax.imshow(np.where(np.eye(10, dtype=bool), np.nan, M), cmap="Greys", norm=nk, aspect="auto")
for i in range(10):
    for j in range(10):
        if i != j: ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=5.2, color="white" if nk(M[i, j]) > .55 else INK, fontweight="bold" if M[i, j] >= 95 else "normal")
ax.set_xticks(range(10), [x[1:] for x in LBL], fontsize=5.8); ax.set_yticks(range(10), [full(a) for a in ARM], fontsize=6.0); ax.tick_params(length=0)
for t, x in zip(list(ax.get_xticklabels()) + list(ax.get_yticklabels()), LBL + LBL): t.set_color(PAT if x[0] == "P" else MAT)
for sp in ax.spines.values(): sp.set_visible(False)
ax.axvline(4.5, color="white", lw=2); ax.axhline(4.5, color="white", lw=2); ax.set_xlabel("Distal arm compared with", labelpad=3)
cax = fig.add_axes([.548, .78, .007, .1]); cb = fig.colorbar(plt.cm.ScalarMappable(nk, "Greys"), cax=cax, orientation="vertical"); cb.set_ticks([40, 70, 100]); cb.ax.tick_params(labelsize=5, length=1.5, pad=1); cb.outline.set_linewidth(.4)
RW7 = [r for r in RW if NOK[r]]; TOP = {r: max(ARM, key=lambda a: len(K["work"][r].get(a, []))) for r in RW7}
# ---- B where along the distal arm the contacts come from (2024, 250-kb bins)
RW7 = [r for r in RW if NOK[r]]; TOP = {r: max(ARM, key=lambda a: len(K["work"][r].get(a, []))) for r in RW7}; MID = "#8A919C"; RST = "#D5D9DF"
hb = .225 / len(RW7)
for i, r in enumerate(RW7):
    bx = fig.add_axes([.705, .715 + (len(RW7) - 1 - i) * hb, .27, hb * .75]); own = " ".join(r.split()[:2]); top = TOP[r]
    c = f"{own.split()[1]}_Hap{1 if own[0] == 'p' else 2}"; Lm = S[c][0][1] / 1e6; e_ = np.arange(0, Lm + .25, .25)
    hT = np.histogram(np.array(KA["work"][r].get(top, [])) / 1e6, bins=e_)[0]
    hO = np.histogram(np.array(KA["work"][r].get(own, [])) / 1e6, bins=e_)[0] if top != own else np.zeros(len(e_) - 1, int)
    hA = np.histogram(np.array([p for a, v in KA["work"][r].items() for p in v]) / 1e6, bins=e_)[0]; hR = hA - hT - hO
    x = e_[:-1]; w = .22
    bx.bar(x, hT, w, align="edge", color=HL if top != own else MID, lw=0); bx.bar(x, hO, w, bottom=hT, align="edge", color=MID, lw=0); bx.bar(x, hR, w, bottom=hT + hO, align="edge", color=RST, lw=0)
    bx.set_xlim(0, 3.9); m = max(hA.max(), 1); bx.set_ylim(0, m * 1.05); bx.set_yticks([0, m], ["0", str(m)], fontsize=4.8); bx.tick_params(axis="y", length=1.5, pad=1)
    bx.set_ylabel(full(own), rotation=0, ha="right", va="center", fontsize=5.8, color=PAT if own[0] == "p" else MAT, labelpad=6)
    if i < len(RW7) - 1: bx.set_xticks([0, 1, 2, 3], []); 
    else: bx.set_xticks([0, 1, 2, 3], ["0", "1", "2", "3"], fontsize=5.5); bx.set_xlabel("Position in the distal arm (Mb from the telomere)", fontsize=6, labelpad=2)
    OUT.append(("B arm", r, top, list(hT), list(hA)))
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=HL), plt.Rectangle((0, 0), 1, 1, color=MID), plt.Rectangle((0, 0), 1, 1, color=RST)], labels=["Other chromosome contacted most", "Assembled chromosome", "Others"],
           frameon=False, fontsize=5.5, ncol=3, loc="lower left", bbox_to_anchor=(.585, .948), handlelength=1, columnspacing=.9, handletextpad=.4)
# ---- C virtual 4C: contacts of each distal arm along the ten acrocentric chromosomes
LEN = {a: g["L"][f"{a.split()[1]}_Hap{1 if a[0] == 'p' else 2}"] / 1e6 for a in ARM}; GAP = 4; X = {}; x = 0
for a in ARM: X[a] = x; x += LEN[a] + GAP
XT = x; BW = 2; H0 = .36; hh = H0 / len(RW7)
for i, r in enumerate(RW7):
    tx = fig.add_axes([.135, .285 + (len(RW7) - 1 - i) * hh, .83, hh * .82]); own = " ".join(r.split()[:2]); top = TOP[r]
    tx.axvspan(X[own], X[own] + LEN[own], color=SH, lw=0, zorder=0)
    if top != own: tx.axvspan(X[top], X[top] + LEN[top], color=HL, alpha=.13, lw=0, zorder=0)
    for t, kw in (("work", dict(color="#3E4450", lw=0)), ("work2019", dict(color=INK, lw=.7))):
        for a in ARM:
            h_, e_ = np.histogram(np.array(K[t][r].get(a, [])) / 1e6, bins=np.arange(0, LEN[a] + BW, BW)); f = 100 * h_ / n(r, t)
            if t == "work": tx.stairs(f, X[a] + e_, fill=True, **kw)
            else: tx.stairs(f, X[a] + e_, **kw)
    pct = lambda t, a: 100 * len(K[t][r].get(a, [])) / n(r, t)
    tx.text(X[top] + LEN[top] * .5 if top != own else X[own] + LEN[own] * .5, 60, f"{pct('work', top):.0f}% / {pct('work2019', top):.0f}%", ha="center", va="top", fontsize=6, color=HL if top != own else INK, fontweight="bold")
    if top != own: tx.text(X[own] + LEN[own] * .5, 60, f"{pct('work', own):.0f}% / {pct('work2019', own):.0f}%", ha="center", va="top", fontsize=6, color=INK2)
    tx.set_xlim(-2, XT); tx.set_ylim(0, 62); tx.set_yticks([0, 50], ["0", "50"], fontsize=5); tx.spines["left"].set_bounds(0, 50)
    tx.set_ylabel(f"{full(own)}\ndistal arm", rotation=0, ha="right", va="center", fontsize=6.2, color=PAT if own[0] == "p" else MAT, labelpad=10)
    if i < len(RW7) - 1: tx.set_xticks([]); tx.spines["bottom"].set_color(LG)
    else:
        tx.set_xticks([X[a] + LEN[a] / 2 for a in ARM], [a.split()[1] for a in ARM], fontsize=6)
        for t_, a in zip(tx.get_xticklabels(), ARM): t_.set_color(PAT if a[0] == "p" else MAT)
        tx.set_xlabel("Chromosome contacted (paternal | maternal), drawn to scale", labelpad=3)
    for a in ARM[5:6]: tx.axvline(X[a] - GAP / 2, color=INK2, lw=.5)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#3E4450"), Line2D([], [], color=INK, lw=.8), plt.Rectangle((0, 0), 1, 1, color=SH), plt.Rectangle((0, 0), 1, 1, color=HL, alpha=.25)],
           labels=["PBMC, 2024", "Cell line, 2019", "Assembled chromosome", "Other chromosome contacted most"], frameon=False, fontsize=5.8, ncol=4, loc="lower left", bbox_to_anchor=(.135, .638), handlelength=1.2, columnspacing=1.5)
fig.text(.965, .647, "y axis: % of the contacts of the arm per 2 Mb", ha="right", fontsize=5.8, color=INK2, va="center")
lab(.005, .99, "A", "Shared 31-mers between distal arms (%)"); lab(.585, .99, "B", "Contacts along each distal arm (PBMC, 2024)"); lab(.005, .675, "C", "Hi-C contacts of each distal arm along the acrocentric chromosomes")
# ---- D share of contacts with the assembled chromosome, KOREF1 and HG002 (same method)
def bars(ax, rows, title):
    for y, (nm, own, oth, tot) in enumerate(rows):
        ax.barh(y, own, .7, color=MID, lw=0); ax.barh(y, oth, .7, left=own, color=HL, lw=0); ax.barh(y, 100 - own - oth, .7, left=own + oth, color=RST, lw=0)
        ax.text(own / 2, y, f"{own:.0f}", ha="center", va="center", fontsize=5.3, color="white" if own >= 8 else INK) if own >= 6 else None
        ax.text(own + oth / 2, y, f"{oth:.0f}", ha="center", va="center", fontsize=5.3, color="white") if oth >= 8 else None
        ax.text(101, y, str(tot), ha="left", va="center", fontsize=5.2, color=INK2)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=5.8); ax.tick_params(axis="y", length=0); ax.set_ylim(len(rows) - .5, -.5); ax.set_xlim(0, 100); ax.spines["left"].set_visible(False)
    for t, r in zip(ax.get_yticklabels(), rows): t.set_color(PAT if r[0].startswith("P") else MAT)
    ax.set_title(title, fontsize=6.6, pad=3, loc="left"); ax.set_xlabel("Hi-C contacts of the distal arm (%)", fontsize=6.3, labelpad=2); ax.tick_params(axis="x", labelsize=5.5)
KR = []
for r in RW7:
    own = " ".join(r.split()[:2]); t = n(r, "work"); po = 100 * len(K["work"][r].get(own, [])) / t; ot = max(100 * len(K["work"][r].get(a, [])) / t for a in ARM if a != own); KR.append((full(own), po, ot, t))
HG = []
for l in list(open(A / "results/hg002_distal_partner.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    if f[0] != "20" or not f[3] or f[3] == "0": continue
    oth = float(f[8].split(";")[0].split()[-1]); assert f[5] == f[1]; HG.append((full(f[1]), float(f[4]), oth, int(f[3])))
bars(fig.add_axes([.135, .045, .33, .14]), KR, "KOREF1-G-TTAGGA (PBMC, 2024)"); bars(fig.add_axes([.635, .045, .33, .14]), HG, "HG002 Q100 v1.1 (public Hi-C library)")
OUT += [("D KOREF1",) + r for r in KR] + [("D HG002",) + r for r in HG]
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=MID), plt.Rectangle((0, 0), 1, 1, color=HL), plt.Rectangle((0, 0), 1, 1, color=RST)], labels=["Assembled chromosome", "Other chromosome contacted most", "Others"],
           frameon=False, fontsize=5.8, ncol=3, loc="lower left", bbox_to_anchor=(.135, .198), handlelength=1, columnspacing=1.2)
fig.text(.965, .206, "numbers at right: contacts", ha="right", fontsize=5.6, color=INK2)
lab(.005, .233, "D", "Hi-C contacts of the distal arms in KOREF1-G-TTAGGA and HG002")
OUTS = [OUTP or str(A / "results/Figure20_distal_arms")]
for o in OUTS:
    for e, dpi in (("png", 400), ("pdf", None)): fig.savefig(f"{o}.{e}", dpi=dpi)
for x in OUT: print(*x)
