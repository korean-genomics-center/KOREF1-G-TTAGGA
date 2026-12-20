"""Same bisulfite reads, two readings: value reported on GRCh38 at CpG sites that one KOREF1 haplotype has lost, and value of the allele that keeps the CpG.
The neighbouring base that bisulfite does not change tells the allele: base p+1 (G or not) in reads of the top strand, base p (C or not) in reads of the bottom strand. Output: work/verify/wgbs_allele.npz, results/wgbs_by_allele.txt"""
import subprocess, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify"; R = A.parents[3]; B = sorted((R / "Results/KOREF_Methyl/Ref_GRCh38/MethylValueExtract.joined").glob("*WGBS*/*.multiple.deduplicated.bam")); ST = "/path/to/conda/envs/ribotin/bin/samtools"; CH = [f"chr{i}" for i in range(1, 23)]; rng = np.random.default_rng(1); S = {}
for c in CH:
    z = np.load(A / f"work/cpg_{c}.npz"); a, b = z["g_hap1"], z["g_hap2"]; p = z["g_pos"]; one = p[((a == 1) & (b == 2)) | ((a == 2) & (b == 1))]; k = p[(a == 2) & (b == 2)]; k = np.sort(rng.choice(k, len(k) // 400, replace=False)); q = np.concatenate([one, k]); o = np.argsort(q); S[c] = (q[o], np.r_[np.ones(len(one), int), np.zeros(len(k), int)][o])
def part(a):
    i, f = a; o = W / f"lib{i}.bam"
    if not o.with_suffix(".bam.bai").exists(): subprocess.run(f"{ST} view -@ 14 -u -L {W}/sites.bed {f} | {ST} sort -@ 14 -m 2G -T {W}/tmp{i} -o {o} - && {ST} index {o}", shell=True, check=True)
    return str(o)
def count(a):
    f, c = a; p = S[c][0]; N = np.zeros((len(p), 2, 2, 2), int); seen = [set() for _ in range(0)]   # site, strand (0 top, 1 bottom), allele (1 keeps the CpG), methylated
    last = {}
    for r in pysam.AlignmentFile(f).fetch(c):
        i = np.searchsorted(p, r.reference_start); j = np.searchsorted(p, r.reference_end - 1)
        if i == j or r.mapping_quality < 10: continue
        m = {x: y for y, x in r.get_aligned_pairs(matches_only=True)}; s, q = r.query_sequence, r.query_qualities; top = r.get_tag("XG") == "CT"
        for k in range(i, j):
            x, y = m.get(p[k]), m.get(p[k] + 1)
            if x is None or y is None or q[x] < 20 or q[y] < 20 or last.get(k) == r.query_name: continue
            u, v = s[x], s[y]
            if top and u in "CT": N[k, 0, int(v == "G"), int(u == "C")] += 1; last[k] = r.query_name
            elif not top and v in "GA": N[k, 1, int(u == "C"), int(v == "G")] += 1; last[k] = r.query_name
    return c, N
if __name__ == "__main__":
    print(len(B), "libraries"); (W / "sites.bed").write_text("".join(f"{c}\t{p}\t{p + 2}\n" for c in CH for p in S[c][0]))
    with Pool(6) as P: L = P.map(part, list(enumerate(B)), chunksize=1)
    T = {c: 0 for c in CH}
    with Pool(120) as P:
        for c, N in P.imap_unordered(count, [(f, c) for f in L for c in CH], chunksize=1): T[c] = T[c] + N
    N = np.concatenate([T[c] for c in CH]); g = np.concatenate([S[c][1] for c in CH]); np.savez_compressed(W / "wgbs_allele.npz", N=N, group=g); out = []
    al = N.sum((1, 2)); raw = np.where(al.sum(1) >= 10, 100 * al[:, 1] / np.maximum(al.sum(1), 1), np.nan)
    st = N.sum(3); lost = st[:, :, 0] / np.maximum(st.sum(2), 1); use = (lost >= .2) & (lost <= .8) & (st.sum(2) >= 10); kn = (N[:, :, 1] * use[:, :, None]).sum(1); true = np.where(kn.sum(1) >= 5, 100 * kn[:, 1] / np.maximum(kn.sum(1), 1), np.nan)
    for k, n in ((1, "lost on one haplotype"), (0, "kept on both, random sample")): x = raw[g == k]; out.append(f"{n}: {np.isfinite(x).sum():,} sites, as reported on GRCh38 median {np.nanmedian(x):.1f}%")
    i = (g == 1) & np.isfinite(raw) & np.isfinite(true); out.append(f"lost on one haplotype, both alleles seen in the reads: {i.sum():,} sites; as reported {np.median(raw[i]):.1f}%, allele with the CpG {np.median(true[i]):.1f}%; kept on both with two alleles (false heterozygous) {((g == 0) & np.isfinite(true)).sum():,} of {(g == 0).sum():,}")
    print("\n".join(out)); (A / "results/wgbs_by_allele.txt").write_text("\n".join(out) + "\n")
