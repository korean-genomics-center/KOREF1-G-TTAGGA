#!/usr/bin/env python3
"""What functional sequence, if any, the residual assembly error touches.

Takes the concordant error regions and the low-QV windows drawn on Figure 16 and
asks how much coding sequence, gene body and candidate cis-regulatory element
they cover, against the whole-assembly totals.

Feature BEDs are the KOREF1-coordinate class files built for the
feature-stratified integrity analysis (draft figure S12), so the
feature definitions match what the supplement already uses.

The error regions are 100 kb bins merged into runs, so their span is an upper
bound on the sequence actually called erroneous. Every overlap reported here is
therefore generous towards the claim that error touches functional sequence.

Writes fig2_error_context_summary.tsv and prints the same table.
"""
# [22_Flagger_SecPhase_KnownIssues] COPY of manuscript/publication/Figures/Main/_data/annotate_fig2_error_regions.py (2026-11-30).
# Changes: figure_utils -> figure_utils_run02 (Flagger run via env FLAGGER_RUN), outputs to env ERRSET_DIR.
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figure_utils_run02 as fu

from build_fig2_tracks import merge, cov, annotation, ERRSET_DIR   # noqa: E402

HERE = Path(__file__).resolve().parent
CLASSES = Path("/path/to/KOREF/Results/KOREF_Genomics/Assembly_QC"
               "/FeatureStratifiedIntegrity/work/hap{h}/classes")
FEATURES = ("CDS", "gene_body", "cCRE")


def load_class(hap, name):
    d = defaultdict(list)
    with open(str(CLASSES).format(h=hap) + f"/{name}.bed") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3 or not p[0].startswith("chr"):
                continue
            d[p[0]].append((int(p[1]), int(p[2])))
    return {c: merge(v) for c, v in d.items()}


def main():
    reg = pd.read_csv(ERRSET_DIR / "fig2_error_regions.tsv", sep="\t")
    qv = pd.read_csv(ERRSET_DIR / "fig2_qv_low.tsv", sep="\t")

    total = defaultdict(int)          # feature bp in the whole assembly
    in_err = defaultdict(int)         # feature bp inside an error region
    in_qv = defaultdict(int)          # feature bp inside a low-QV window
    n_reg_hit = defaultdict(int)      # error regions touching the feature
    n_qv_hit = defaultdict(int)
    asm_bp = err_bp = qv_bp = 0

    for hap in (1, 2):
        ann = annotation(hap)
        asm_bp += sum(a["len"] for a in ann.values())
        feats = {f: load_class(hap, f) for f in FEATURES}
        for f, d in feats.items():
            total[f] += sum(e - s for ivs in d.values() for s, e in ivs)

        for _, r in reg[reg["hap"] == hap].iterrows():
            err_bp += r["end"] - r["start"]
            for f in FEATURES:
                ov = cov(feats[f].get(r["chr"], []), r["start"], r["end"])
                in_err[f] += ov
                if ov > 0:
                    n_reg_hit[f] += 1
        for _, w in qv[qv["hap"] == hap].iterrows():
            qv_bp += w["end"] - w["start"]
            for f in FEATURES:
                ov = cov(feats[f].get(w["chr"], []), w["start"], w["end"])
                in_qv[f] += ov
                if ov > 0:
                    n_qv_hit[f] += 1

    rows = []
    for f in FEATURES:
        rows.append({
            "feature": f,
            "assembly_Mb": total[f] / 1e6,
            "pct_of_assembly": 100 * total[f] / asm_bp,
            "bp_in_error_regions": in_err[f],
            "pct_of_feature_in_error": 100 * in_err[f] / total[f],
            "pct_of_error_span": 100 * in_err[f] / err_bp,
            "obs_over_exp": (in_err[f] / err_bp) / (total[f] / asm_bp),
            "n_regions_touching": n_reg_hit[f],
            "bp_in_lowQV_windows": in_qv[f],
            "n_lowQV_touching": n_qv_hit[f],
        })
    out = pd.DataFrame(rows)
    out.to_csv(ERRSET_DIR / "fig2_error_context_summary.tsv", sep="\t", index=False,
               float_format="%.6g")

    print(f"assembly {asm_bp/1e6:.1f} Mb; {len(reg)} error regions span "
          f"{err_bp/1e6:.2f} Mb; {len(qv)} low-QV windows span {qv_bp/1e3:.0f} kb\n")
    print(f"{'feature':<11}{'asm Mb':>9}{'% asm':>8}{'in err kb':>11}"
          f"{'% of feat':>11}{'% of err':>10}{'obs/exp':>9}{'regions':>9}"
          f"{'QV wins':>9}")
    for r in rows:
        print(f"{r['feature']:<11}{r['assembly_Mb']:>9.1f}"
              f"{r['pct_of_assembly']:>8.2f}{r['bp_in_error_regions']/1e3:>11.1f}"
              f"{r['pct_of_feature_in_error']:>11.4f}{r['pct_of_error_span']:>10.2f}"
              f"{r['obs_over_exp']:>9.2f}{r['n_regions_touching']:>9d}"
              f"{r['n_lowQV_touching']:>9d}")
    print(f"\nwrote {ERRSET_DIR / 'fig2_error_context_summary.tsv'}")


if __name__ == "__main__":
    main()
