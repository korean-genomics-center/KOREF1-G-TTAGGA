#!/usr/bin/env python3
"""Split the concordant error BASES across repeat classes.

fig2_error_regions.tsv records 100 kb bins merged into runs, so its span (25.6
Mb) overstates what the tools actually called. The Results sentence quotes the
called bases, so the partition has to use the same unit: the union of the
Flagger, GCI, CRAQ and NucFlag intervals, clipped to the concordant bins. That
union is 13.5 Mb and matches the error-free percentages in the panel subtitles.

Writes fig2_error_base_partition.tsv and prints the same table.
"""
# [22_Flagger_SecPhase_KnownIssues] COPY of manuscript/publication/Figures/Main/_data/partition_fig2_error_bases.py (2026-11-30).
# Changes: figure_utils -> figure_utils_run02 (Flagger run via env FLAGGER_RUN), outputs to env ERRSET_DIR.
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import build_error_bins as be                                   # noqa: E402
from build_error_bins import ERRSET_DIR                         # noqa: E402
from build_fig2_tracks import merge, subtract, cov, annotation   # noqa: E402

MIN_FRAC, MIN_TOOLS = 0.01, 2
ORDER = ("Satellite", "SD", "rDNA", "Telomere", "Unique")


def main():
    con = pd.read_csv(ERRSET_DIR / "error_bins_100kb.tsv", sep="\t")
    con = con[(con["error_frac"] > MIN_FRAC) & (con["n_tools"] >= MIN_TOOLS)]

    err_bp = defaultdict(int)      # called bases per class
    asm_bp = defaultdict(int)      # class size in the assembly
    total = 0

    for hap in (1, 2):
        union = be.merge([iv for fn in (be.flagger_intervals, be.gci_intervals,
                                        be.craq_intervals, be.nucflag_intervals)
                          for iv in fn(hap)])
        keep = defaultdict(list)
        for _, r in con[con["hap"] == hap].iterrows():
            keep[r["chr"]].append((r["start"], r["end"]))

        for c, a in annotation(hap).items():
            L = a["len"]
            k = merge(keep.get(c, []))
            called = merge([(max(s, ks), min(e, ke))
                            for s, e in union.get(c, []) for ks, ke in k
                            if min(e, ke) > max(s, ks)])
            total += sum(e - s for s, e in called)

            rd, sat, sd = a["rdna"], a["sat"], a["sd"]
            tel = subtract(subtract(subtract(a["tel"], rd), sat), sd)
            cls = {"rDNA": rd, "Satellite": sat, "SD": sd, "Telomere": tel}
            cls["Unique"] = subtract(subtract(subtract(subtract(
                [(0, L)], rd), sat), sd), tel)
            for name, ivs in cls.items():
                asm_bp[name] += sum(e - s for s, e in ivs)
                err_bp[name] += sum(cov(ivs, s, e) for s, e in called)

    asm = sum(asm_bp.values())
    rows = [{"class": k, "error_Mb": err_bp[k] / 1e6,
             "pct_of_error": 100 * err_bp[k] / total,
             "assembly_Mb": asm_bp[k] / 1e6,
             "pct_of_assembly": 100 * asm_bp[k] / asm} for k in ORDER]
    pd.DataFrame(rows).to_csv(ERRSET_DIR / "fig2_error_base_partition.tsv", sep="\t",
                              index=False, float_format="%.6g")

    print(f"concordant error bases {total/1e6:.2f} Mb = {100*total/asm:.3f}% "
          f"of {asm/1e6:.1f} Mb\n")
    print(f"{'class':<11}{'err Mb':>9}{'% of err':>10}{'% of asm':>10}")
    for r in rows:
        print(f"{r['class']:<11}{r['error_Mb']:>9.2f}{r['pct_of_error']:>10.1f}"
              f"{r['pct_of_assembly']:>10.2f}")
    rep = total - err_bp["Unique"]
    print(f"\nrepeat classes together {rep/1e6:.2f} Mb = {100*rep/total:.1f}% "
          f"of the called bases; unique {err_bp['Unique']/1e6:.2f} Mb")
    print(f"wrote {ERRSET_DIR / 'fig2_error_base_partition.tsv'}")


if __name__ == "__main__":
    main()
