#!/usr/bin/env python3
"""02_methylation.py - CpG methylation (ONT duplex, 5mC) of every CpG-context element of each haplotype.

Input : modkit pileups of 11 ONT duplex flow cells, reads of each haplotype aligned to their own haplotype
        (hap1ref/chrN.hp1, hap2ref/chrN.hp2; autosomes only), and the cgi_elements track (island, shore, shelf, open sea),
        which tiles the whole genome.
For every element: summed modified calls (code m) and valid calls over all CpGs of the element and all flow cells.
Output: work/methylation_elements.hap{1,2}.tsv.gz (chrom, start, end, type, n_cpg, nmod, nvalid)
"""
import gzip, os
from glob import glob
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
P2 = os.environ.get("KOREF_RELEASES", "/path/to/KOREF/portal_release/releases")
M = os.environ.get("ONT_5MC_PILEUP", f"{R}/20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects/methyl_ont/p1-ont-duplex-dualref-v1/pileup")
L = Path(__file__).resolve().parents[1]
CH = [f"chr{i}" for i in range(1, 23)]

def elements(h):
    e = pd.read_csv(f"{P2}/korefome-p1-annotation-tracks-v3/tracks/KOREF1_HAP{h}/cpg/cgi_elements.bed.gz", sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "type"])
    return {c: g.sort_values("start").reset_index(drop=True) for c, g in e.groupby("chrom")}

def one(job):
    h, c = job; e = EL[h][c]; st = e["start"].to_numpy(); en = e["end"].to_numpy()
    nm = np.zeros(len(e), np.int64); nv = np.zeros(len(e), np.int64); nc = np.zeros(len(e), np.int64); files = sorted(glob(f"{M}/*/hap{h}ref/{c}.hp{h}.cpg.bedmethyl"))
    assert len(files) == 11, (h, c, len(files))
    for f in files:
        d = pd.read_csv(f, sep="\t", header=None, usecols=[1, 3, 9, 11], names=["pos", "code", "nvalid", "nmod"], dtype={"pos": np.int64, "code": "category", "nvalid": np.int64, "nmod": np.int64})
        d = d[d["code"] == "m"]; i = np.searchsorted(st, d["pos"].to_numpy(), "right") - 1; ok = (i >= 0) & (d["pos"].to_numpy() < en[np.clip(i, 0, None)])
        np.add.at(nm, i[ok], d["nmod"].to_numpy()[ok]); np.add.at(nv, i[ok], d["nvalid"].to_numpy()[ok]); np.add.at(nc, i[ok], 1)
    o = e.copy(); o["n_cpg_calls"] = nc; o["nmod"] = nm; o["nvalid"] = nv; return h, o

if __name__ == "__main__":
    EL = {h: elements(h) for h in (1, 2)}
    with Pool(int(os.environ.get("THREADS", 24))) as p: res = p.map(one, [(h, c) for h in (1, 2) for c in CH])
    for h in (1, 2):
        o = pd.concat([x for k, x in res if k == h]); o.to_csv(L / f"work/methylation_elements.hap{h}.tsv.gz", sep="\t", index=False)
        print(h, len(o), "CpG calls", int(o["n_cpg_calls"].sum()), "mean 5mC", round(o["nmod"].sum() / o["nvalid"].sum() * 100, 1))
