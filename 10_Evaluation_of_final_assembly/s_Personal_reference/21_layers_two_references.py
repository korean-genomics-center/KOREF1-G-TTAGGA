"""The same measures for GRCh38 and CHM13, from the 5-kb tiles of both KOREF1 haplotypes: bases and CpG sites of KOREF1 without a counterpart, CpG sites of the reference that KOREF1 lacks, and the 5mC of the former.
Output: work/layers_<chr>.npz (status of each KOREF1 CpG on each reference), work/layers_summary.tsv, work/unaligned_<ref>.tsv (runs >= 300 bp)"""
import collections, re, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; CG = re.compile(r"(\d+)([MIDNSHP=X])")
REF = {"grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
COMP = np.zeros(256, np.uint8); COMP[:] = ord("N")
for a, b in zip("ACGT", "TGCA"): COMP[ord(a)] = ord(b)
def run(a):
    k, h, c = a; q = np.frombuffer(pysam.FastaFile(str(Z / f"KOREF1_HAP{h}.fa.gz")).fetch(c).upper().encode(), np.uint8); L = len(q); ch = np.full(L, -1, np.int8); tp = np.full(L, -1, np.int64); st = np.zeros(L, np.int8); fa = pysam.FastaFile(str(REF[k])); names = {n: i for i, n in enumerate(fa.references)}; aln = np.zeros(L, np.uint8)      # reference base facing each KOREF1 base
    seqs = {}; lost = collections.defaultdict(list); kept = collections.defaultdict(list); pre = f"h{h}|{c}|"
    for l in open(W / f"tiles.{k}.paf"):
        if not l.startswith(pre): continue
        f = l.rstrip("\n").split("\t"); i = int(f[0].split("|")[2])
        if f[5] not in seqs: seqs[f[5]] = np.frombuffer(fa.fetch(f[5]).upper().encode(), np.uint8)
        r = seqs[f[5]]; p = int(f[7]); fw = f[4] == "+"; x = i + (int(f[2]) if fw else int(f[3])); loc = []
        for n, o in CG.findall(next(z for z in f[12:] if z.startswith("cg:Z:"))[5:]):
            n = int(n)
            if o in "M=X":
                if fw: aln[x:x + n] = r[p:p + n]; tp[x:x + n] = np.arange(p, p + n); b = q[x:x + n]; x += n
                else: aln[x - n:x] = COMP[r[p:p + n]][::-1]; tp[x - n:x] = np.arange(p, p + n)[::-1]; b = COMP[q[x - n:x]][::-1]; x -= n
                if f[5] == c and int(f[11]) >= 20 and n > 1: s = r[p:p + n]; y = np.flatnonzero((s[:-1] == 67) & (s[1:] == 71)); ok = (b[y] == 67) & (b[y + 1] == 71); kept[0].append(p + y[ok]); lost[0].append(p + y[~ok])
                p += n
            elif o == "I": x += n if fw else -n
            elif o in "DN": p += n
    pos = np.flatnonzero((q[:-1] == 67) & (q[1:] == 71)); s = np.where((aln[pos] == 67) & (aln[pos + 1] == 71) & (np.abs(tp[pos] - tp[pos + 1]) == 1), 2, np.where((aln[pos] > 0) & (aln[pos + 1] > 0), 1, 0)).astype(np.int8)
    u = np.flatnonzero(np.diff(np.concatenate([[0], (aln == 0).astype(np.int8), [0]]))); u = np.stack([u[::2], u[1::2]]); g = lambda d: np.unique(np.concatenate(d[0])) if d[0] else np.array([], int)
    return k, h, c, L, int((aln == 0).sum()), int(((aln > 0) & (aln != q)).sum()), pos, s, u[:, u[1] - u[0] >= 300], g(lost), g(kept), len(np.flatnonzero((seqs[c][:-1] == 67) & (seqs[c][1:] == 71))) if c in seqs else 0
if __name__ == "__main__":
    J = [(k, h, c) for c in CH for k in REF for h in (1, 2) if not (c == "chrX" and h == 1)]; D = {}; U = {k: [] for k in REF}; T = collections.defaultdict(lambda: collections.Counter())
    with Pool(46) as P:
        for k, h, c, L, un, mm, pos, s, u, lo, ke, nr in P.imap_unordered(run, J): D[k, h, c] = (pos, s, lo, ke); T[k][f"bp_h{h}"] += L; T[k][f"unaligned_h{h}"] += un; T[k][f"mismatch_h{h}"] += mm; U[k] += [(f"hap{h}", c, a, b) for a, b in u.T]
    for c in CH:
        z = np.load(A / f"work/cpg_{c}.npz"); out = {}
        for h in (1, 2):
            if ("grch38", h, c) not in D: continue
            pos = D["grch38", h, c][0]; m = np.zeros(len(pos)); n = np.zeros(len(pos)); i = np.searchsorted(z[f"hap{h}_pos"], pos); i = np.minimum(i, len(z[f"hap{h}_pos"]) - 1); ok = z[f"hap{h}_pos"][i] == pos; m[ok] = z[f"hap{h}_m"][i[ok]]; n[ok] = z[f"hap{h}_n"][i[ok]]; out[f"pos{h}"] = pos; out[f"m{h}"], out[f"n{h}"] = m, n
            for k in REF:
                s = D[k, h, c][1]; out[f"{k}{h}"] = s; v = n >= 5
                for j, nm in ((2, "cpg_kept"), (1, "cpg_changed"), (0, "cpg_absent")): T[k][f"{nm}_h{h}"] += int((s == j).sum())
                T[k][f"measured_missing_h{h}"] += int(((s != 2) & v).sum()); T[k][f"meth_missing_h{h}"] += float((m[(s != 2) & v] / n[(s != 2) & v]).sum())
            s1, s2 = D["grch38", h, c][1], D["chm13", h, c][1]; T["both"][f"cpg_missing_h{h}"] += int(((s1 != 2) & (s2 != 2)).sum())
        for k in REF:
            if (k, 1, c) in D: a, b = D[k, 1, c], D[k, 2, c]; l1, l2 = np.setdiff1d(a[2], a[3]), np.setdiff1d(b[2], b[3]); T[k]["ref_cpg_lost_both"] += len(np.intersect1d(l1, l2)); T[k]["ref_cpg_lost_one"] += len(np.intersect1d(l1, b[3])) + len(np.intersect1d(l2, a[3]))
        np.savez(A / f"work/layers_{c}.npz", **out)
    pd.DataFrame(T).to_csv(A / "work/layers_summary.tsv", sep="\t"); print(pd.DataFrame(T).to_string())
    for k in REF: pd.DataFrame(sorted(U[k]), columns="hap chrom start end".split()).to_csv(A / f"work/unaligned_{k}.tsv", sep="\t", index=False); print(k, "runs", len(U[k]))
