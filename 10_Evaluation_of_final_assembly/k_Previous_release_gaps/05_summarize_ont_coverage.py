#!/usr/bin/env python3
"""
05_summarize_ont_coverage.py - ONT UL yield / coverage by read-length class,
with and without the QV>=15 filter, before and after the 1.5 kb edge trim.

Input : work/ont_readscan/<run>.readstats.tsv.gz  (ont_readscan.c: len_raw qv_raw len_trim qv_trim)
        one file per raw dorado-sup FASTQ in Resources/RawData_WGS/KOREF-S1/Blood/ONT (30 UL runs);
        run 20240517_1158_P2S-01506-A_PAW05050_41d38976 has no UL_Filtered .stat file, i.e. it was
        not used by the assembly filtering (29 runs used).
QV    : -10*log10(mean per-base error probability) (same as filter_read_with_stats.py).
Output: results/tables/ont_coverage.tsv, results/tables/ont_coverage_per_run.tsv
"""
import glob
import os

import numpy as np
import pandas as pd

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
EXCLUDED = "20240517_1158_P2S-01506-A_PAW05050_41d38976"
GENOME = {"3.10Gb": 3.10e9, "3.05Gb": 3.05e9}

files = sorted(glob.glob(f"{A}/work/ont_readscan/*.readstats.tsv.gz"))
assert len(files) == 30, len(files)
frames, per_run = [], []
for f in files:
    run = os.path.basename(f).replace(".readstats.tsv.gz", "")
    d = pd.read_csv(f, sep="\t", header=None, names=["len", "qv", "len_t", "qv_t"],
                    dtype={"len": np.int64, "qv": np.float32, "len_t": np.int64, "qv_t": np.float32})
    d["used"] = run != EXCLUDED
    frames.append(d)
    per_run.append(dict(run=run, used_in_assembly_filtering=run != EXCLUDED, n_reads=len(d),
                        bases=int(d.len.sum()),
                        n_ge100kb_trim=int((d.len_t >= 100_000).sum()),
                        n_ge100kb_trim_QV15=int(((d.len_t >= 100_000) & (d.qv_t >= 15)).sum())))
D = pd.concat(frames, ignore_index=True)
del frames


def n50(lengths):
    if len(lengths) == 0:
        return 0
    x = np.sort(lengths)[::-1]
    c = np.cumsum(x)
    return int(x[np.searchsorted(c, c[-1] / 2)])


rows = []
for runset, sub in [("all_30_runs", D), ("29_runs_used", D[D.used])]:
    for stage, L, Q in [("raw (dorado sup, untrimmed)", sub.len.to_numpy(), sub.qv.to_numpy()),
                        ("edge-trimmed 1.5 kb/end (assembly input definition)",
                         sub.len_t.to_numpy(), sub.qv_t.to_numpy())]:
        for minlen in [0, 50_000, 100_000]:
            for qv in [None, 15]:
                m = (L >= max(minlen, 1))
                if qv is not None:
                    m &= Q >= qv
                b = int(L[m].sum())
                r = dict(run_set=runset, stage=stage,
                         min_length=f">={minlen // 1000} kb" if minlen else "all",
                         qv_filter="QV>=15" if qv else "none",
                         n_reads=int(m.sum()), bases=b, Gb=round(b / 1e9, 2), read_N50_bp=n50(L[m]))
                for k, g in GENOME.items():
                    r[f"coverage_x_{k}"] = round(b / g, 1)
                rows.append(r)

out = pd.DataFrame(rows)
out.to_csv(f"{A}/results/tables/ont_coverage.tsv", sep="\t", index=False)
pd.DataFrame(per_run).to_csv(f"{A}/results/tables/ont_coverage_per_run.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.to_string(index=False))
