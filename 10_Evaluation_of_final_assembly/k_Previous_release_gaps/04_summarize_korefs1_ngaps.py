#!/usr/bin/env python3
"""
04_summarize_korefs1_ngaps.py — summarise N-runs found by 03_korefs1_ngaps.py.

Assemblies (KOREF_TTAGGA/Resources/ReferenceGenome/KOREF_S1/):
  merged   = KOREF_S1v2.1_merged.genome.fa  == NCBI GCA_020497085.1 (KOREF_S1v2.1, 2,901,817,378 bp;
             NCBI: 2,229 scaffolds / 3,997 contigs; the local file also carries chrM -> 2,230 seqs)
  Paternal / Maternal = haplotype FASTAs used as SyRI queries in 11_KOREF_S1_Comparison
Scopes:
  all          every sequence in the FASTA
  chromosomes  chr1-22, chrX, chrY (as present)
  syri_set     only the chromosomes compared by SyRI (Paternal: chr1-22+chrY; Maternal: chr1-22+chrX)
Outputs: results/tables/korefs1_v2.1_Ngaps_summary.tsv, korefs1_v2.1_Ngaps_size_distribution.tsv,
         korefs1_v2.1_Ngaps_per_chrom.tsv, results/beds/korefs1_v2.1_<label>.ngaps.bed
"""
import shutil

import numpy as np
import pandas as pd

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
W = f"{A}/work/ngaps"
AUTO = [f"chr{i}" for i in range(1, 23)]
CHR = set(AUTO + ["chrX", "chrY"])
SYRI = {"Paternal": set(AUTO + ["chrY"]), "Maternal": set(AUTO + ["chrX"])}
BINS = [(1, 100), (100, 101), (101, 1_000), (1_000, 10_000), (10_000, 100_000), (100_000, 10**12)]
BLAB = ["1-99 bp", "100 bp (exact)", "101 bp-1 kb", "1-10 kb", "10-100 kb", ">=100 kb"]

summ, dist, perchr = [], [], []
for label in ["merged", "Paternal", "Maternal"]:
    g = pd.read_csv(f"{W}/korefs1_v2.1_{label}.ngaps.bed", sep="\t", header=None,
                    names=["seq", "start", "end", "len"])
    s = pd.read_csv(f"{W}/korefs1_v2.1_{label}.seqsummary.tsv", sep="\t")
    shutil.copy(f"{W}/korefs1_v2.1_{label}.ngaps.bed", f"{A}/results/beds/korefs1_v2.1_{label}.ngaps.bed")
    scopes = {"all": set(s.seq), "chromosomes": CHR & set(s.seq)}
    if label in SYRI:
        scopes["syri_set"] = SYRI[label]
    for scope, seqs in scopes.items():
        gg = g[g.seq.isin(seqs)]
        ss = s[s.seq.isin(seqs)]
        L = gg.len.to_numpy()
        summ.append(dict(assembly=f"KOREF_S1v2.1_{label}", scope=scope, n_sequences=len(ss),
                         seq_length_bp=int(ss.length.sum()), n_Ngaps=len(L), Ngap_bp=int(L.sum()),
                         Ngap_Mb=round(L.sum() / 1e6, 4),
                         pct_N=round(100 * L.sum() / ss.length.sum(), 4),
                         min_bp=int(L.min()) if len(L) else 0,
                         median_bp=float(np.median(L)) if len(L) else 0,
                         mean_bp=round(float(L.mean()), 1) if len(L) else 0,
                         max_bp=int(L.max()) if len(L) else 0,
                         n_seq_with_gap=int((ss.n_gaps > 0).sum())))
        for (lo, hi), lab in zip(BINS, BLAB):
            x = L[(L >= lo) & (L < hi)]
            dist.append(dict(assembly=f"KOREF_S1v2.1_{label}", scope=scope, size_bin=lab,
                             n_Ngaps=len(x), Ngap_bp=int(x.sum())))
    for _, r in s[s.seq.isin(CHR)].iterrows():
        perchr.append(dict(assembly=f"KOREF_S1v2.1_{label}", seq=r.seq, length_bp=r.length,
                           n_Ngaps=r.n_gaps, Ngap_bp=r.gap_bp))

T = f"{A}/results/tables"
pd.DataFrame(summ).to_csv(f"{T}/korefs1_v2.1_Ngaps_summary.tsv", sep="\t", index=False)
pd.DataFrame(dist).to_csv(f"{T}/korefs1_v2.1_Ngaps_size_distribution.tsv", sep="\t", index=False)
pd.DataFrame(perchr).to_csv(f"{T}/korefs1_v2.1_Ngaps_per_chrom.tsv", sep="\t", index=False)
print(pd.DataFrame(summ).to_string(index=False))
print(pd.DataFrame(dist).to_string(index=False))
