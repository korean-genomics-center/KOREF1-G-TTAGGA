"""What bisulfite sequencing of the same person reports on GRCh38 at CpG sites that KOREF1 does not have (6 whole-genome libraries, calls with >= 10 reads per strand, made on GRCh38 in 2023).
Output: work/wgbs_grch38.npz-like columns in work/wgbs_<chr>.npz, results/wgbs_lost_cpg.txt"""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parents[1]; R = A.parents[3]; B = R / "Results/KOREF_Methyl/Ref_GRCh38/MethylCpGMin.joined"; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
def lib(f):
    d = pd.read_csv(f, sep="\t", dtype={"chr": "category", "strand": "category"}); d["m"] = d.coverage * d.freqC / 100; d["p"] = d.start - np.where(d.strand == "-", 2, 1); return {c: x[["p", "strand", "coverage", "m"]] for c, x in d.groupby("chr", observed=True) if c in CH}
if __name__ == "__main__":
    fs = sorted(x for x in B.glob("*WGBS*/*.methyl_cpg_min.tsv") if "pair_merged" not in x.name); print(len(fs), "libraries")
    with Pool(len(fs)) as P: L = P.map(lib, fs)
    tot = {k: [] for k in ("cat", "m", "n")}
    for c in CH:
        z = np.load(A / f"work/cpg_{c}.npz"); p = z["g_pos"]; m, n = np.zeros(len(p)), np.zeros(len(p)); off = 0
        for d in L:
            if c not in d: continue
            d = d[c]; i = np.searchsorted(p, d.p.values).clip(0, len(p) - 1); k = p[i] == d.p.values; off += (~k).sum(); np.add.at(m, i[k], d.m.values[k]); np.add.at(n, i[k], d.coverage.values[k])
        np.savez_compressed(A / f"work/wgbs_{c}.npz", m=m, n=n); a, b = z["g_hap1"], z["g_hap2"]
        cat = np.select([(a == 2) & (b == 2), (a == 1) & (b == 1), ((a == 1) & (b == 2)) | ((a == 2) & (b == 1))], ["kept on both haplotypes", "lost on both haplotypes", "lost on one haplotype"], "other"); tot["cat"].append(cat); tot["m"].append(m); tot["n"].append(n); print(c, len(p), "calls off a CpG", off, flush=True)
    t = pd.DataFrame({k: np.concatenate(v) for k, v in tot.items()}); t["f"] = 100 * t.m / t.n.where(t.n >= 10)
    for k, d in t.groupby("cat"): f = d.f.dropna(); print(f"{k}: {len(d):,} GRCh38 CpGs, {len(f):,} with a bisulfite call; median {f.median():.1f}%, <=10% {100 * (f <= 10).mean():.1f}%, 10-90% {100 * ((f > 10) & (f < 90)).mean():.1f}%, >=90% {100 * (f >= 90).mean():.1f}%")
