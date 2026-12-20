"""Counts of CpG sites that differ between KOREF1 and GRCh38 or between the two haplotypes, and their 5mC (ONT duplex, >= 5 calls). Output: results/cpg_summary.txt"""
from pathlib import Path
import numpy as np
A = Path(__file__).resolve().parents[1]; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; Z = [np.load(A / f"work/cpg_{c}.npz") for c in CH]; out = []
def p(*a): out.append(" ".join(map(str, a))); print(out[-1])
cat = lambda k, zz=Z: np.concatenate([z[k] for z in zz])
def meth(f): return f"measured {len(f):,}; <20% {100 * (f < 20).mean():.1f}%, 20-80% {100 * ((f >= 20) & (f <= 80)).mean():.1f}%, >80% {100 * (f > 80).mean():.1f}%, median {np.median(f):.0f}%"
for h in ("hap1", "hap2"):
    zz = Z[:22] if h == "hap1" else Z; g, o, a, m, n = (cat(f"{h}_{k}", zz) for k in ("grch38", "other", "aln", "m", "n")); f = np.where(n >= 5, 100 * m / np.maximum(n, 1), np.nan); p(f"== {h}: CpGs {len(g):,}")
    for nm, k in (("also CpG in GRCh38", g == 2), ("aligned, but no CpG in GRCh38", g == 1), ("no aligned base pair in GRCh38 (inserted or new sequence)", g == 0)): p(f"  {nm}: {k.sum():,} ({100 * k.mean():.1f}%);", meth(f[k & ~np.isnan(f)]))
    zz = Z[:22]; g, o, m, n = (cat(f"{h}_{k}", zz) for k in ("grch38", "other", "m", "n")); f = np.where(n >= 5, 100 * m / np.maximum(n, 1), np.nan)
    for nm, k in (("CpG on both haplotypes", o == 2), ("base change removes the CpG on the other haplotype", o == 1), ("no aligned base pair on the other haplotype", o == 0)): p(f"  autosomes, {nm}: {k.sum():,} ({100 * k.mean():.1f}%);", meth(f[k & ~np.isnan(f)]))
zz = Z[:22]; a, b = cat("g_hap1", zz), cat("g_hap2", zz); p(f"== GRCh38 autosomal CpGs {len(a):,}: kept on both {((a == 2) & (b == 2)).sum():,}; lost by base change on both {((a == 1) & (b == 1)).sum():,}, on one {(((a == 1) & (b == 2)) | ((a == 2) & (b == 1))).sum():,}")
s1 = cat("g_hap1_b", zz)[(a == 1) & (b == 1)]; u, c = np.unique(s1, return_counts=True); p("  replaced by", {x.decode(): int(y) for x, y in sorted(zip(u, c), key=lambda v: -v[1])})
(A / "results/cpg_summary.txt").write_text("\n".join(out) + "\n")
