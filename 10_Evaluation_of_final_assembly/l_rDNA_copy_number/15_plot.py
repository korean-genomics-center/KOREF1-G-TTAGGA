#!/usr/bin/env python3
"""Figure: (a) read depth across the 11 assembled rDNA arrays (+/-300 kb), normalised to genome haploid depth;
(b) k-mer copy-number profile along the KY962518 unit; (c) assembled units vs read-based evidence per array.
usage: 15_plot.py <analysis_dir>
"""
import sys
import os
import csv
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1]
T = f"{D}/results/tables"
W = f"{D}/work"


def rtsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


arrays = rtsv(f"{T}/assembled_units_per_array.tsv")
order = [a["array_id"] for a in arrays]
coords = {}
for l in open(f"{W}/arrays/arrays.diploid_coords.bed"):
    c, s, e, n = l.split()
    coords[n] = (int(s), int(e))

fig = plt.figure(figsize=(15, 13))
gs = fig.add_gridspec(5, 4, height_ratios=[1, 1, 1, 1.1, 1.1], hspace=0.65, wspace=0.28)
col = {"hifi_q0": "#1f77b4", "ont_q0": "#d62728"}
lab = {"hifi_q0": "HiFi", "ont_q0": "ONT"}
win = defaultdict(lambda: defaultdict(list))
if os.path.exists(f"{T}/rdna_array_depth_windows.tsv"):
    for r in rtsv(f"{T}/rdna_array_depth_windows.tsv"):
        if r["dataset"] in col:
            win[r["array_id"]][r["dataset"]].append((int(r["start"]), float(r["depth_ratio"])))
for i, aid in enumerate(order):
    ax = fig.add_subplot(gs[i // 4, i % 4])
    s, e = coords[aid]
    ax.axvspan(0, (e - s) / 1e3, color="#e9d8f5", lw=0)
    for ds, pts in win[aid].items():
        pts.sort()
        ax.plot([(x - s) / 1e3 for x, _ in pts], [y for _, y in pts], color=col[ds], lw=0.9, label=lab[ds])
    ax.axhline(1, color="grey", lw=0.6, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 200)
    ax.set_title(aid.replace("__", " ").replace("_", ":", 1), fontsize=8)
    ax.tick_params(labelsize=7)
    if i % 4 == 0:
        ax.set_ylabel("depth / genome\nhaploid median", fontsize=7)
    if i == 0:
        ax.legend(fontsize=6, loc="upper right", frameon=False)
ax = fig.add_subplot(gs[2, 3])
ax.axis("off")
ax.text(0, 0.5, "(a) Read depth in 5 kb windows across each\nassembled array (purple) and 300 kb flanks,\n"
        "divided by the genome-wide haploid median\n(primary secphase-corrected alignments, MAPQ>=0).\n"
        "x: kb from array start (DJ side).", fontsize=8, va="center")

# (b) CN profile along the unit
axb = fig.add_subplot(gs[3, :])
pp = f"{T}/rdna_kmer_cn_profile.tsv"
if os.path.exists(pp):
    prof = rtsv(pp)
    keys = [k for k in prof[0] if k.startswith("CN_")]
    cmap = {"CN_assembly_hap1+hap2": "#7f7f7f", "CN_hifi": "#1f77b4", "CN_illumina": "#2ca02c"}
    for k in keys:
        pts = sorted((int(r["centre"]), float(r[k])) for r in prof)
        # 501-k-mer running median
        xs, ys = [], []
        h = 250
        vals = [y for _, y in pts]
        for j in range(h, len(pts) - h, 50):
            w = sorted(vals[j - h:j + h])
            xs.append(pts[j][0] / 1e3)
            ys.append(w[len(w) // 2])
        axb.plot(xs, ys, color=cmap.get(k, "k"), lw=1.2,
                 label=k[3:].replace("assembly_hap1+hap2", "assembly (hap1+hap2)").replace("hifi", "HiFi 31-mers").replace("illumina", "Illumina 31-mers"))
    # alignment-depth profiles of all recruited reads on the unit (1 kb bins / per-copy genome depth)
    dep = rtsv(f"{T}/rdna_array_depth.tsv")[0]
    for tech, bk, cc in (("ont", "ont_q0_baseline", "#d62728"), ("hifi", "hifi_q0_baseline", "#1f77b4")):
        up = f"{W}/recruit/{tech}.unit_depth.tsv"
        if os.path.exists(up):
            d = [int(l.split()[2]) for l in open(up)]
            base = float(dep[bk])
            xs = [(i + 500) / 1e3 for i in range(0, len(d) - 999, 1000)]
            ys = [sum(d[i:i + 1000]) / 1000 / base for i in range(0, len(d) - 999, 1000)]
            axb.plot(xs, ys, color=cc, lw=1.2, ls="--", label=f"{tech.upper()} alignment depth")
    for nm, a, b in (("18S", 3658, 5526), ("5.8S", 6597, 6753), ("28S", 7921, 12971)):
        axb.axvspan(a / 1e3, b / 1e3, color="#fde9c9", lw=0)
        axb.text((a + b) / 2e3, 0.97, nm, transform=axb.get_xaxis_transform(), ha="center", va="top", fontsize=7)
    axb.set_xlabel("KY962518 position (kb)", fontsize=8)
    axb.set_ylabel("copies per diploid genome\n(running median of\nrDNA-specific 31-mers)", fontsize=8)
    axb.legend(fontsize=7, frameon=False, ncol=5, loc="lower right")
    axb.set_title("(b) read-based copy number along the 45S unit (k-mer: GC-matched depth ratio; dashed: alignment depth of all recruited reads)", fontsize=9, loc="left")
    axb.tick_params(labelsize=7)

# (c) per-array assembled vs read evidence
axc = fig.add_subplot(gs[4, :])
pa = f"{T}/rdna_per_array.tsv"
if os.path.exists(pa):
    pr = {r["array_id"]: r for r in rtsv(pa)}
    x = list(range(len(order)))
    def g(k):
        out = []
        for a in order:
            try:
                out.append(float(pr[a].get(k, "nan")))
            except ValueError:
                out.append(float("nan"))
        return out
    w = 0.27
    axc.bar([i - w for i in x], g("assembled_coding_units"), w, color="#7f7f7f", label="assembled 45S units")
    axc.bar(x, g("ont_lower_bound_units"), w, color="#d62728", label="ONT flank-anchored lower bound (units)")
    axc.bar([i + w for i in x], g("ont_depth_implied_units"), w, color="#9467bd",
            label="ONT depth-implied units (array read depth / per-copy depth x assembled units)")
    axc.set_xticks(x)
    axc.set_xticklabels([a.split("__")[0] + " " + a.split("__")[1].split("_")[0] +
                         ("b" if a.endswith("6962898") else "") for a in order], fontsize=7, rotation=30)
    axc.set_ylabel("45S units", fontsize=8)
    axc.legend(fontsize=7, frameon=False)
    axc.set_title("(c) assembled units vs read-based evidence per array", fontsize=9, loc="left")
    axc.tick_params(labelsize=7)
fig.savefig(f"{D}/results/figures/rdna_cn_depth.png", dpi=200, bbox_inches="tight")
fig.savefig(f"{D}/results/figures/rdna_cn_depth.pdf", bbox_inches="tight")
print("ok")
