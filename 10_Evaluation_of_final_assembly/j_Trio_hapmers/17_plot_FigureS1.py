#!/usr/bin/env python3
"""Figure 2: HiFi 31-mer spectrum by trio inheritance (A) and the haploid-coverage strip
before (B, trimmed parental reads, count >= 5) and after (C, untrimmed, count >= 4) regenerating the hap-mers.
Input: work/hapmers/{OLD_k31_HiFi_auto,NEW_k31_HiFi_par3}/{inherited_hapmers.hist,cutoffs.txt}. Output: <argv[1]>.{png,pdf}"""
import sys, collections
from pathlib import Path
sys.path.insert(0, "/path/to/KOREF/Manuscripts/Figures/_style")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from grnar_style import apply_style
apply_style()
H = Path(__file__).resolve().parents[1] / "work/hapmers"
C = {"shared": "#009E73", "pat": "#CD313A", "mat": "#0047A0", "child": "#3A3A3A"}


def load(d):
    h = collections.defaultdict(dict)
    for l in open(H / d / "inherited_hapmers.hist"):
        a = l.split()
        if not a[1].isdigit(): continue
        k = "child" if "child" in a[0] or "read" in a[0] else "shared" if "shared" in a[0] else "pat" if "00020" in a[0] or a[0] == "paternal" else "mat" if "00016" in a[0] or a[0] == "maternal" else None
        assert k, a[0]
        h[k][int(a[1])] = int(a[2])
    assert set(h) == set(C)
    return h


def curves(ax, h):
    for k in ("shared", "pat", "mat", "child"):
        x = sorted(i for i in h[k] if i <= 260); ax.plot(x, [h[k][i] / 1e6 for i in x], color=C[k], lw=1.1, zorder=3, solid_joinstyle="round")


old, new = load("OLD_k31_HiFi_auto"), load("NEW_k31_HiFi_par3")
fig = plt.figure(figsize=(6.9, 5.3))
a = fig.add_axes([0.075, 0.575, 0.905, 0.385]); b = fig.add_axes([0.075, 0.08, 0.425, 0.365]); c = fig.add_axes([0.555, 0.08, 0.425, 0.365])
curves(a, new); a.set_xlim(0, 250); a.set_ylim(0, 82); a.set_yticks(range(0, 81, 20))
for lo, hi, t in ((30, 54, "1n"), (70, 110, "2n")):
    x = max(range(lo, hi), key=lambda i: new["shared"][i]); a.text(x, new["shared"][x] / 1e6 + 1.8, f"{t}, {x}×", ha="center", va="bottom", fontsize=7.5); print("shared", t, x, new["shared"][x])
a.text(112, 45, "Shared by both parents", color=C["shared"], fontsize=8, fontweight="bold")
a.text(7, 60, "Child-only\n(sequencing errors)", color=C["child"], fontsize=8, fontweight="bold", va="center")
a.add_patch(Rectangle((12, 0), 88, 2.6, fill=False, ec="#777777", lw=0.8, zorder=6)); a.text(128, 5.0, "box: enlarged in B and C", fontsize=7.5, color="#555555")
for ax, h, t in ((b, old, "Trimmed parental reads,\nparental count ≥5"), (c, new, "Untrimmed parental reads,\nparental count ≥4")):
    curves(ax, h); ax.set_xlim(12, 100); ax.set_ylim(0, 2.6); ax.set_xticks(range(20, 101, 20)); ax.set_yticks([0, 1, 2])
    px = max(range(30, 60), key=lambda i: h["pat"][i]); pm = max(range(30, 60), key=lambda i: h["mat"][i]); r = 100 * h["child"][px] / h["pat"][px]
    print(t, "pat peak", px, h["pat"][px], "mat peak", pm, h["mat"][pm], "child at pat peak", h["child"][px], f"{r:.2f}%", "child max 30-60", max(h["child"][i] for i in range(30, 60)))
    ax.axvline(px, color="#AAAAAA", lw=0.7, ls="--", zorder=1)
    ax.text(57, 1.62, "Paternal hap-mers", color=C["pat"], fontsize=8, fontweight="bold"); ax.text(57, 1.28, "Maternal hap-mers", color=C["mat"], fontsize=8, fontweight="bold")
    ax.annotate(f"Child-only: {r:.1f}% of\nthe paternal peak", (px + 1.5, h["child"][px] / 1e6), (66, 0.66), fontsize=8, fontweight="bold", color=C["child"], va="center",
                arrowprops=dict(arrowstyle="-", color=C["child"], lw=0.7, shrinkA=2, shrinkB=2))
    ax.text(98.5, 2.52, t, fontsize=8, ha="right", va="top")
for ax, l, x0 in ((a, "A", 0.012), (b, "B", 0.012), (c, "C", 0.512)):
    ax.set_xlabel("$k$-mer multiplicity in HiFi reads ($k$ = 31)", fontsize=8.5); ax.tick_params(labelsize=8); ax.grid(axis="y", color="#EEEEEE", lw=0.5, zorder=0)
    ax.spines[["top", "right"]].set_visible(False); fig.text(x0, ax.get_position().y1 + 0.012, l, fontsize=12, fontweight="bold")
a.set_ylabel("Distinct $k$-mers (millions)", fontsize=8.5); b.set_ylabel("Distinct $k$-mers (millions)", fontsize=8.5)
for x in ("png", "pdf"): fig.savefig(f"{sys.argv[1]}.{x}", dpi=600)
