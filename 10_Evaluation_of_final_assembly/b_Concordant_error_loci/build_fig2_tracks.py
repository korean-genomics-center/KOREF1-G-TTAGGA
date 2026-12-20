#!/usr/bin/env python3
"""Build the three tracks drawn on the Figure 16 ideogram.

Outputs, all written next to this script:

  fig2_bins_1mb.tsv      per 1 Mb bin, the exclusive rDNA / satellite / SD
                         fractions. Their sum is the grey ramp painted inside
                         the chromosome body.
  fig2_error_regions.tsv the >=2-tool concordant structural errors, adjacent
                         100 kb bins merged into regions. One red triangle per
                         region (regions closer than 3 Mb are merged again at
                         draw time, where they would overlap in print).
  fig2_qv_low.tsv        10 kb Merqury windows below QV 40. One black star each.

Layers are made exclusive in the order rDNA, satellite, SD, so the three
fractions sum to the repeat content of a bin without double counting.
Satellite is cenSat with the transition (ct_) intervals included. SD is Biser
err_lt30, recent plus ancient.

Input for the error regions is error_bins_100kb.tsv, written by
build_error_bins.py, which unions Flagger, GCI, CRAQ and NucFlag calls.
"""
# [22_Flagger_SecPhase_KnownIssues] COPY of manuscript/publication/Figures/Main/_data/build_fig2_tracks.py (2026-11-30).
# Changes: figure_utils -> figure_utils_run02 (Flagger run via env FLAGGER_RUN), outputs to env ERRSET_DIR.
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figure_utils_run02 as fu
import os
ERRSET_DIR = Path(os.environ.get("ERRSET_DIR", str(Path(__file__).resolve().parents[1] / "work" / "errset_run02_sexfix")))
ERRSET_DIR.mkdir(parents=True, exist_ok=True)


HERE = Path(__file__).resolve().parent
BIN = 1_000_000
SAT_KEYS = ("hor", "mon", "HSat", "bSat", "gSat", "mixedAlpha")

BASE = Path("/path/to/KOREF")
SD_BED = (BASE / "Results/KOREF_Assembly/Repeat_Annotation/Segmental_Duplication"
          "/Biser/Hap{h}/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.masked"
          ".SD.check_overlap.filt_overlap_50.err_lt30.merged.bed")
QV_WIN = (BASE / "Results/KOREF_Assembly/Assembly_Evaluation/Merqury_Evaluation"
          "/Merqury_QV_per_window/PolishedASM.KOREF_S1.Trio_Specific.UpperCase"
          ".Polish_R8.SV_SNV.hap{h}.QV_per_window.k21.chunked.10000.qv")
ERR_BINS = ERRSET_DIR / "error_bins_100kb.tsv"

QV_CUT = 40.0
MIN_FRAC = 0.01        # same bin filter as the published error-free figure
MIN_TOOLS = 2


# ── interval helpers ────────────────────────────────────────────────────────
def merge(ivs):
    if not ivs:
        return []
    ivs = sorted(ivs)
    out = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def subtract(a, b):
    """a minus b, both lists of merged, sorted (start, end)."""
    out = []
    for s, e in a:
        cur = s
        for bs, be in b:
            if be <= cur or bs >= e:
                continue
            if bs > cur:
                out.append((cur, min(bs, e)))
            cur = max(cur, be)
            if cur >= e:
                break
        if cur < e:
            out.append((cur, e))
    return out


def cov(ivs, s, e):
    return sum(min(y, e) - max(x, s) for x, y in ivs if y > s and x < e)


def bed_named(path):
    """BED with a name column, tolerant of header and track lines."""
    rows = []
    for line in open(path):
        if line.startswith(("#", "track", "browser")):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 3 or not p[0].startswith("chr"):
            continue
        try:
            s, e = int(p[1]), int(p[2])
        except ValueError:
            continue
        rows.append((p[0], s, e, p[3] if len(p) > 3 else ""))
    return pd.DataFrame(rows, columns=["chr", "start", "end", "name"])


def by_chr(df):
    d = defaultdict(list)
    for c, g in df.groupby("chr"):
        d[c] = merge(list(zip(g["start"].astype(int), g["end"].astype(int))))
    return d


# ── per-haplotype annotation ────────────────────────────────────────────────
def annotation(hap):
    chr_len = {c: L for c, L
               in fu.fasta_lengths_from_fai(fu.hap_path(hap, "fai")).items()
               if c.startswith("chr")}
    censat = bed_named(fu.PATH_CENSAT[hap])
    nm = censat["name"].astype(str)
    is_rdna = nm.str.contains("rDNA", case=False)
    is_sat = ((nm.str.contains("|".join(SAT_KEYS), case=False)
               | nm.str.startswith("ct_")) & ~is_rdna)

    rdna_c = by_chr(censat[is_rdna])
    sat_c = by_chr(censat[is_sat])
    sd_c = by_chr(fu.load_bed3(str(SD_BED).format(h=hap)))
    tel_c = by_chr(fu.load_telomere_regions(fu.hap_path(hap, "tel"), chr_len))

    out = {}
    for c, L in chr_len.items():
        r = rdna_c.get(c, [])
        s = subtract(sat_c.get(c, []), r)
        out[c] = {"len": L, "rdna": r, "sat": s,
                  "sd": subtract(subtract(sd_c.get(c, []), r), s),
                  "tel": tel_c.get(c, [])}
    return out


def qv_low(hap):
    """10 kb windows below QV_CUT. Windows with no assembly-only k-mer report
    QV as inf and are skipped."""
    rows = []
    for line in open(str(QV_WIN).format(h=hap)):
        p = line.rstrip("\n").split("\t")
        m = re.match(r"::(.+):(\d+)-(\d+)$", p[0])
        if not m or p[3] == "inf":
            continue
        q = float(p[3])
        if q < QV_CUT:
            rows.append((hap, m.group(1), int(m.group(2)), int(m.group(3)),
                         int(p[1]), q))
    return rows


def error_regions(hap, con):
    """Merge adjacent concordant 100 kb bins into regions."""
    rows = []
    for c, g in con[con["hap"] == hap].groupby("chr"):
        cur = None
        for _, r in g.sort_values("start").iterrows():
            if cur is None:
                cur = [r["start"], r["end"], int(r["n_tools"])]
            elif r["start"] <= cur[1]:
                cur[1] = r["end"]
                cur[2] = max(cur[2], int(r["n_tools"]))
            else:
                rows.append((hap, c, *cur))
                cur = [r["start"], r["end"], int(r["n_tools"])]
        if cur is not None:
            rows.append((hap, c, *cur))
    return rows


def main():
    err = pd.read_csv(ERR_BINS, sep="\t")
    con = err[(err["error_frac"] > MIN_FRAC) & (err["n_tools"] >= MIN_TOOLS)]

    bin_rows, reg_rows, qv_rows = [], [], []
    ann = {}
    for hap in (1, 2):
        ann[hap] = annotation(hap)
        qv_rows += qv_low(hap)
        reg_rows += error_regions(hap, con)
        for c, a in ann[hap].items():
            L = a["len"]
            for b in range(0, L, BIN):
                e = min(b + BIN, L)
                n = e - b
                bin_rows.append((hap, c, b, e,
                                 cov(a["rdna"], b, e) / n,
                                 cov(a["sat"], b, e) / n,
                                 cov(a["sd"], b, e) / n))

    bins = pd.DataFrame(bin_rows, columns=["hap", "chr", "start", "end",
                                           "rdna", "sat", "sd"])
    bins["repeat_frac"] = (bins["rdna"] + bins["sat"] + bins["sd"]).clip(0, 1)
    bins.to_csv(ERRSET_DIR / "fig2_bins_1mb.tsv", sep="\t", index=False,
                float_format="%.4f")

    qv = pd.DataFrame(qv_rows, columns=["hap", "chr", "start", "end",
                                        "asm_only_kmer", "qv"])
    qv.to_csv(ERRSET_DIR / "fig2_qv_low.tsv", sep="\t", index=False,
              float_format="%.2f")

    # context of each error region, for the Results text and the caption
    reg = pd.DataFrame(reg_rows, columns=["hap", "chr", "start", "end",
                                          "max_tools"])
    ctx = []
    for _, r in reg.iterrows():
        a = ann[r["hap"]][r["chr"]]
        n = r["end"] - r["start"]
        ctx.append({k: round(cov(a[k], r["start"], r["end"]) / n, 4)
                    for k in ("rdna", "sat", "sd", "tel")})
    reg = pd.concat([reg, pd.DataFrame(ctx, index=reg.index)], axis=1)
    reg.to_csv(ERRSET_DIR / "fig2_error_regions.tsv", sep="\t", index=False)

    print(f"fig2_bins_1mb.tsv       {len(bins):6d} bins, "
          f"repeat_frac >=0.5 in {int((bins.repeat_frac >= .5).sum())} "
          f"({100 * (bins.repeat_frac >= .5).mean():.1f}% of the assembly)")
    print(f"fig2_error_regions.tsv  {len(reg):6d} regions "
          f"(hap1 {int((reg.hap == 1).sum())}, hap2 {int((reg.hap == 2).sum())}) "
          f"from {len(con)} concordant 100 kb bins")
    print(f"fig2_qv_low.tsv         {len(qv):6d} windows below QV {QV_CUT:.0f} "
          f"(hap1 {int((qv.hap == 1).sum())}, hap2 {int((qv.hap == 2).sum())}), "
          f"lowest {qv.qv.min():.1f}")


if __name__ == "__main__":
    main()
