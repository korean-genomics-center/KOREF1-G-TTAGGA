#!/usr/bin/env python3
"""k-mer depth-ratio rDNA copy number.

CN(k-mer) = read count of an rDNA k-mer / haploid single-copy depth, where haploid depth = median read count of
control k-mers that occur exactly once in hap1 and once in hap2 (i.e. 2 copies per diploid genome) / 2.
rDNA k-mers used: occur once in the KY962518 unit and zero times in the assembly outside the 11 canonical arrays.
GC-matched version: each rDNA k-mer is normalised by the control median of its own 31-mer GC count
(bins with < 300 controls are pooled with neighbours).
The same pipeline applied to the assembly k-mer counts (hap1 + hap2) returns the ASSEMBLED copy number (sanity check).
CI: 1 kb block bootstrap over unit positions (2,000 replicates) x control bootstrap.
usage: 09_kmer_cn.py <kmer_dir> <out_summary.tsv> <out_profile.tsv> dataset=countsfile [dataset=countsfile ...]
"""
import sys
import random
import statistics as st
from collections import defaultdict

CODING = {"18S", "5.8S", "28S"}
GROUPS = {
    "45S_coding_18S_5.8S_28S": lambda r, g: r in CODING,
    "18S": lambda r, g: r == "18S",
    "28S": lambda r, g: r == "28S",
    "ETS_ITS": lambda r, g: r in {"5ETS", "3ETS", "ITS1", "ITS2"},
    "IGS": lambda r, g: r == "IGS",
    "whole_unit": lambda r, g: True,
    # moderate-GC k-mers (12-19 of 31 bases G/C, ~40-60%) are least affected by Illumina/HiFi GC bias
    "whole_unit_GC40-60": lambda r, g: 12 <= g <= 19,
}


COMP = str.maketrans("ACGT", "TGCA")


def load_counts(p):
    """k-mer -> count; keys re-canonicalised lexicographically (meryl's canonical form uses a different base
    order than jellyfish/this script, so meryl-printed k-mers may be the reverse complement)."""
    d = {}
    for l in open(p):
        x = l.split()
        if len(x) < 2:
            continue
        k = x[0]
        k = min(k, k.translate(COMP)[::-1])
        d[k] = d.get(k, 0) + int(x[1])
    return d


def gc(k):
    return sum(ch in "GC" for ch in k)


def main():
    kd, out_sum, out_prof = sys.argv[1:4]
    datasets = [a.split("=", 1) for a in sys.argv[4:]]
    h1 = load_counts(f"{kd}/asm_hap1.counts.tsv")
    h2 = load_counts(f"{kd}/asm_hap2.counts.tsv")
    ar = load_counts(f"{kd}/asm_arrays.counts.tsv")
    asm = {k: h1.get(k, 0) + h2.get(k, 0) for k in h1}
    ctrl = [l.strip() for l in open(f"{kd}/control_candidates.fa") if not l.startswith(">")]
    ctrl = [k for k in ctrl if h1.get(k) == 1 and h2.get(k) == 1]
    rows = [l.rstrip("\n").split("\t") for l in open(f"{kd}/rdna_unit_kmers.tsv")][1:]
    rdna = []
    for k, s, c, reg, g, occ in rows:
        outside = h1.get(k, 0) + h2.get(k, 0) - ar.get(k, 0)
        if occ == "1" and outside == 0:
            rdna.append((k, int(s), int(c), reg, int(g)))
    datasets = [("assembly_hap1+hap2", None)] + datasets
    so = open(out_sum, "w")
    so.write("dataset\tkmer_group\tn_kmers\tn_control_kmers\tcontrol_median_diploid\thaploid_depth\t"
             "CN_median_raw\tCN_median_GCmatched\tCN_GCmatched_IQR\tCN_GCmatched_95CI\n")
    prof = {}
    rng = random.Random(1)
    for name, path in datasets:
        cnt = asm if path is None else load_counts(path)
        cv = [cnt.get(k, 0) for k in ctrl]
        cmed = st.median(cv)
        # GC-binned control medians
        byg = defaultdict(list)
        for k, v in zip(ctrl, cv):
            byg[gc(k)].append(v)
        gmed = {}
        for g in range(32):
            lo, hi, pool = g, g, list(byg.get(g, []))
            while len(pool) < 300 and (lo > 0 or hi < 31):
                lo, hi = max(0, lo - 1), min(31, hi + 1)
                pool = [v for x in range(lo, hi + 1) for v in byg.get(x, [])]
            gmed[g] = st.median(pool) if pool else cmed
        raw = {}
        gcm = {}
        for k, s, c, reg, g in rdna:
            raw[k] = cnt.get(k, 0) / (cmed / 2)
            gcm[k] = cnt.get(k, 0) / (gmed[g] / 2) if gmed[g] > 0 else float("nan")
        prof[name] = gcm
        for gname, f in GROUPS.items():
            sel = [(k, s) for k, s, c, reg, g in rdna if f(reg, g)]
            if not sel:
                continue
            vr = [raw[k] for k, _ in sel]
            vg = sorted(gcm[k] for k, _ in sel)
            q1, q3 = vg[len(vg) // 4], vg[3 * len(vg) // 4]
            # block bootstrap (1 kb blocks along the unit) + control bootstrap
            blocks = defaultdict(list)
            for k, s in sel:
                blocks[s // 1000].append(k)
            bl = list(blocks.values())
            boots = []
            for _ in range(2000 if path is not None else 200):
                ks = [k for b in (rng.choice(bl) for _ in bl) for k in b]
                cs = [rng.choice(cv) for _ in range(2000)]
                fac = cmed / st.median(cs) if st.median(cs) > 0 else 1.0
                boots.append(st.median(gcm[k] for k in ks) * fac)
            boots.sort()
            lo, hi = boots[int(0.025 * len(boots))], boots[int(0.975 * len(boots)) - 1]
            so.write(f"{name}\t{gname}\t{len(sel)}\t{len(ctrl)}\t{cmed}\t{cmed/2:.2f}\t{st.median(vr):.1f}\t"
                     f"{st.median(vg):.1f}\t{q1:.1f}-{q3:.1f}\t{lo:.1f}-{hi:.1f}\n")
    po = open(out_prof, "w")
    names = [n for n, _ in datasets]
    po.write("kmer\tstart\tcentre\tregion\tgc\t" + "\t".join(f"CN_{n}" for n in names) + "\n")
    for k, s, c, reg, g in rdna:
        po.write(f"{k}\t{s}\t{c}\t{reg}\t{g}\t" + "\t".join(f"{prof[n][k]:.2f}" for n in names) + "\n")


if __name__ == "__main__":
    main()
