#!/usr/bin/env python3
"""Every Flagger-derived manuscript number, for one Flagger run.

env FLAGGER_RUN = orig | run02 (see figure_utils_run02.py). Writes
work/flagger_metrics_<run>.tsv with columns: item, key, platform, hap, value, source.

Sources reproduced (same arithmetic as the submitted scripts):
  - Fig 8D donut + bar titles   : plot_Figure1.py (_wg_pct, _region_data, _bar_title)
  - Fig 8D stacked bars         : figure_utils.compute_error_by_region
  - Table 8                    : Flagger prediction_summary_final.tsv (base_level %, ALL_SIZES)
  - draft figure S6 dumbbell/subtitle and Table 6 Flagger column (ONT): Hap bp / chr length
    (plot_FigureS4_flagger.py; Table 6 note: "Flagger = winnowmap ONT reliable-base %")
  - Table S4 Flagger rows       : non-Hap blocks of the ONT BED
  - Per-haplotype context %     : Hap bp inside each Final_Annotations BED, per haplotype
"""
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figure_utils_run02 as fu  # noqa: E402

RUN = fu.FLAGGER_RUN
OUT = HERE.parent / "work" / f"flagger_metrics_{RUN}.tsv"
ANN = fu.BASE / "Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Annotations/Final_Annotations"
CATS = ["WHOLE_GENOME", "AUTOSOME", "SEX", "Non_CNTR_and_Non_SD", "CNTR_or_SD", "CNTR", "SD",
        "CNTR_active_hor", "CNTR_hsat1A", "CNTR_hsat1B", "CNTR_hsat2", "CNTR_hsat3", "CNTR_bsat",
        "AUTOSOME_Non_CNTR_and_Non_SD"]
PLAT = ("HiFi", "ONT")
SUM = {"HiFi": fu.PATH_FLAGGER_HIFI, "ONT": fu.PATH_FLAGGER_ONT}
SEX = {1: "chrY", 2: "chrX"}
rows = []


def add(item, key, plat, hap, value, source):
    rows.append((item, key, plat, hap, value, source))


def merge(ivs):
    ivs = sorted(ivs)
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def ov(a, b):
    """overlap bp of two merged sorted lists"""
    i = j = t = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if e > s:
            t += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t


def bed_by_chr(path, label=None):
    d = defaultdict(list)
    for line in open(path):
        if not line.startswith("chr"):
            continue
        p = line.rstrip("\n").split("\t")
        if label is not None and p[3] not in label:
            continue
        d[p[0]].append((int(p[1]), int(p[2])))
    return {c: merge(v) for c, v in d.items()}


def on_hap(c, h):
    return c.endswith(f"_Hap{h}") or c == SEX[h]


# ---- 1. Flagger's own summary (diploid): Table 8, donut, text claims ----
summ = {}
for plat in PLAT:
    for line in open(SUM[plat]):
        p = line.rstrip("\n").split("\t")
        if len(p) < 12 or p[0] != "PREDICTION":
            continue
        if (p[1], p[3], p[5], p[6]) != ("base_level", "annotation", "ALL_SIZES", "ALL_LABELS"):
            continue
        if p[2] == "percentage":
            summ[(plat, p[4])] = dict(Err=float(p[7]), Dup=float(p[8]), Hap=float(p[9]), Col=float(p[10]))
        elif p[2] == "count":
            summ[(plat, p[4], "n")] = sum(float(x) for x in p[7:12])
    for cat in CATS:
        for lab in ("Hap", "Err", "Dup", "Col"):
            add("TableS5", f"{cat}.{lab}_pct", plat, "diploid", summ[(plat, cat)][lab],
                f"{SUM[plat]}")
        add("TableS5", f"{cat}.bases_assessed", plat, "diploid", int(summ[(plat, cat, "n")]), f"{SUM[plat]}")
    wg = summ[(plat, "WHOLE_GENOME")]
    add("Fig2D", "donut_correctly_haploid_pct", plat, "diploid", wg["Hap"], str(SUM[plat]))
    add("Fig2D", "bar_title_total_error_pct", plat, "diploid", round(wg["Err"] + wg["Dup"] + wg["Col"], 2), str(SUM[plat]))

for key, cat in (("text_min_WG_correctly_haploid_pct", "WHOLE_GENOME"),
                 ("text_min_CNTR_pct", "CNTR"), ("text_min_SD_pct", "SD"),
                 ("text_min_active_HOR_pct", "CNTR_active_hor")):
    add("Text", key, "min(HiFi,ONT)", "diploid", min(summ[(p, cat)]["Hap"] for p in PLAT),
        "prediction_summary_final.tsv (both platforms)")

# ---- 2. Fig 8D stacked bars (plot_Figure1.py _region_data) ----
chr_len = {h: fu.fasta_lengths_from_fai(fu.hap_path(h, "fai")) for h in (1, 2)}
centr = {h: fu.load_bed3(fu.hap_path(h, "centr")) for h in (1, 2)}
sd = {h: fu.load_bed3(fu.hap_path(h, "sd")) for h in (1, 2)}
rdna = {h: fu.load_rdna_bed(fu.PATH_CENSAT[h]) for h in (1, 2)}
for plat in PLAT:
    rr = []
    for h in (1, 2):
        fb = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[plat][h], hap=h)
        rr.append(fu.compute_error_by_region(fb, chr_len[h], centr[h], sd[h], rdna[h]))
    tot_all = sum(rr[0][1][c] + rr[1][1][c] for c in fu.REGION_CATS)
    mbp_all = 0
    for c in fu.REGION_CATS:
        cat_bp = 0
        for lab in ("Err", "Dup", "Col"):
            v = rr[0][0][lab][c] + rr[1][0][lab][c]
            cat_bp += v
            add("Fig2D", f"bar_{c}.{lab}_Mb", plat, "diploid", round(v / 1e6, 4), "compute_error_by_region")
        mbp_all += cat_bp
        add("Fig2D", f"bar_{c}.total_Mb", plat, "diploid", round(cat_bp / 1e6, 2), "compute_error_by_region")
        add("Fig2D", f"bar_{c}.pct_of_genome", plat, "diploid", round(100 * cat_bp / tot_all, 3), "compute_error_by_region")
    add("Fig2D", "bar_title_total_error_Mb", plat, "diploid", round(mbp_all / 1e6, 1), "compute_error_by_region")

# ---- 3. per-chromosome / per-haplotype reliable % (draft figure S6, Table 6) ----
for plat in PLAT:
    for h in (1, 2):
        clen = {c: L for c, L in chr_len[h].items() if c.startswith("chr")}
        df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[plat][h], hap=h)
        thb = tb = 0
        for c, L in clen.items():
            sub = df[(df["chr"] == c) & (df["label"] == "Hap")]
            hb = int((sub["end"] - sub["start"]).sum())
            add("FigS6_TableS4", f"{c}.reliable_pct", plat, f"hap{h}", round(100 * hb / L, 4),
                str(fu.PATH_FLAGGER_BED[plat][h]))
            thb += hb
            tb += L
        add("FigS6", "subtitle_reliable_pct", plat, f"hap{h}", round(100 * thb / tb, 4),
            str(fu.PATH_FLAGGER_BED[plat][h]))

# ---- 4. per-haplotype context % (Final_Annotations BEDs, diploid naming) ----
for plat in PLAT:
    paths = {h: fu.PATH_FLAGGER_BED[plat][h] for h in (1, 2)}
    lab_iv = {}
    for h in (1, 2):
        for lab in ("Hap", "Err", "Dup", "Col"):
            d = bed_by_chr(paths[h], {lab})
            lab_iv[(h, lab)] = {c: v for c, v in d.items() if on_hap(c, h)}
    for cat in CATS:
        ann = bed_by_chr(ANN / f"{cat}.bed")
        for h in (1, 2):
            a = {c: v for c, v in ann.items() if on_hap(c, h)}
            tot = sum(e - s for v in a.values() for s, e in v)
            if tot == 0:
                continue
            for lab in ("Hap", "Err", "Dup", "Col"):
                b = sum(ov(lab_iv[(h, lab)].get(c, []), v) for c, v in a.items())
                add("PerHap", f"{cat}.{lab}_pct", plat, f"hap{h}", round(100 * b / tot, 4), f"{ANN}/{cat}.bed")
            add("PerHap", f"{cat}.bases", plat, f"hap{h}", tot, f"{ANN}/{cat}.bed")

# ---- 5. Table S4 Flagger rows (ONT non-Hap blocks) ----
for h in (1, 2):
    df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED["ONT"][h], hap=h)
    nh = df[df["label"] != "Hap"]
    add("TableS6", "flagger_ONT_n_regions", "ONT", f"hap{h}", len(nh), str(fu.PATH_FLAGGER_BED["ONT"][h]))
    add("TableS6", "flagger_ONT_bp", "ONT", f"hap{h}", int((nh["end"] - nh["start"]).sum()), str(fu.PATH_FLAGGER_BED["ONT"][h]))
    for lab in ("Err", "Dup", "Col"):
        x = df[df["label"] == lab]
        add("TableS6", f"flagger_ONT_{lab}_n", "ONT", f"hap{h}", len(x), str(fu.PATH_FLAGGER_BED["ONT"][h]))

with open(OUT, "w") as fh:
    fh.write("item\tkey\tplatform\thap\tvalue\tsource\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"[{RUN}] wrote {OUT} ({len(rows)} rows)")
