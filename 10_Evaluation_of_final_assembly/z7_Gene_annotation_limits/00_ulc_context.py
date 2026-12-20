#!/usr/bin/env python3
"""Sequence context of the 1,552 unknown-likely-coding (ULC) gene models of KOREF1-G-TTAGGA (Figure 21A, B).
Input : analyses/13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv (final status, after the sensitive re-mapping of step 06)
        sequence classes (rDNA, satellite, segmental duplication, telomere) and centromeres as used for Table 10 (analyses 22 and 40)
        known-issues track v5 (analyses/40_KnownIssues_Landscape/results)
Output: work/ulc_context.tsv (one row per model), work/genome_context.tsv (share of the assembly in each class and distance band),
        work/tracks.tsv (segmental duplications, satellites and centromeres of each chromosome)"""
import os, sys, collections
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parent.parent; P1 = A.parents[1]; A22 = P1 / "analyses/22_Flagger_SecPhase_KnownIssues"
os.environ["FLAGGER_RUN"] = "run02"; sys.dont_write_bytecode = True; sys.path.insert(0, str(A22 / "scripts"))
import figure_utils_run02 as fu
from build_fig2_tracks import annotation
t = pd.read_csv(P1 / "analyses/13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv", sep="\t")
def runs_(v):
    d = np.flatnonzero(np.diff(np.concatenate(([0], v.astype(np.int8), [0])))); return d.reshape(-1, 2).tolist()
rd = lambda p: [l.rstrip("\n").split("\t") for l in open(p) if l.strip() and not l.startswith(("#", "track", "browser"))]
CL = ("unique", "rDNA", "satellite", "SD", "telomere"); D = 5_000_000
G = collections.Counter(); out = []; TR = []
for h in (1, 2):
    lens = {c: n for c, n in fu.fasta_lengths_from_fai(fu.hap_path(h, "fai")).items() if c.startswith("chr")}
    ann = annotation(h); cen = {r[0]: (int(r[1]), int(r[2])) for r in rd(fu.hap_path(h, "centr"))}
    ki = collections.defaultdict(list)
    for r in rd(P1 / f"analyses/40_KnownIssues_Landscape/results/known_issues_v5.base_level.hap{h}.bed"): ki[r[0]].append((int(r[1]), int(r[2])))
    for c, n in lens.items():
        code = np.zeros(n, np.int8)
        for i, key in ((4, "tel"), (3, "sd"), (2, "sat"), (1, "rdna")):
            for a, b in ann[c][key]: code[int(a):int(b)] = i
        for i, nm in enumerate(CL): G[nm] += int((code == i).sum())
        cs, ce = cen[c]; near_c = np.zeros(n, bool); near_c[max(0, cs - D):min(n, ce + D)] = True; near_e = np.zeros(n, bool); near_e[:D] = True; near_e[-D:] = True
        TR += [(("paternal" if h == 1 else "maternal"), c, n, k, a, b) for k, key in (("SD", "sd"), ("satellite", "sat")) for a, b in runs_(code == {"sd": 3, "sat": 2}[key])] + [(("paternal" if h == 1 else "maternal"), c, n, "centromere", cs, ce)]
        G["all"] += n; G["near_centromere"] += int(near_c.sum()); G["near_end"] += int(near_e.sum()); G["SD_or_satellite"] += int(((code == 2) | (code == 3)).sum())
        for _, r in t[(t.hap == f"hap{h}") & (t.koref1_chrom == c)].iterrows():
            s, e = int(r.koref1_start), int(r.koref1_end); seg = code[s:e]; fr = {nm: float((seg == i).mean()) for i, nm in enumerate(CL)}
            cls = max(fr, key=fr.get); m = (s + e) // 2
            out.append((r.gene_id, "paternal" if h == 1 else "maternal", c, s, e, n, cls, fr["SD"], bool(near_c[m]), bool(near_e[m]), any(a < e and b > s for a, b in ki[c])))
o = pd.DataFrame(out, columns="gene_id haplotype chrom start end chrom_len seq_class sd_fraction near_centromere_5Mb near_end_5Mb in_known_issues".split())
assert len(o) == len(t) == 1552
o.to_csv(A / "work/ulc_context.tsv", sep="\t", index=False)
pd.DataFrame(TR, columns="haplotype chrom chrom_len kind start end".split()).to_csv(A / "work/tracks.tsv", sep="	", index=False)
pd.Series(G).to_csv(A / "work/genome_context.tsv", sep="\t", header=["bases"])
print({k: round(100 * v / G["all"], 2) for k, v in G.items()}); print((o.seq_class.value_counts(normalize=True) * 100).round(1).to_dict())
print("near centromere", round(100 * o.near_centromere_5Mb.mean(), 1), "near end", round(100 * o.near_end_5Mb.mean(), 1), "known issues", int(o.in_known_issues.sum()))
