"""CpG sites of each KOREF1 haplotype against GRCh38 and against the other haplotype, with their measured methylation (autosomes and X).
For every KOREF1 CpG: status in GRCh38 (shared / aligned but no CpG / not aligned) and in the other haplotype, 5mC from ONT duplex (11 flow cells).
For every GRCh38 CpG: status on each haplotype, and bisulfite calls of the same person made on GRCh38 (6 whole-genome libraries). Output: work/cpg_hap{1,2}.npz, work/cpg_grch38.npz (per chromosome), results/cpg_summary.txt
usage: 04_cpg_sites.py <step: map|meth>"""
import glob, gzip, re, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; R = A.parents[3]; P4 = R / "20_Projects/P4_Haplotype_Multiomics/work"; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"
FA = {"hap1": Z / "KOREF1_HAP1.fa.gz", "hap2": Z / "KOREF1_HAP2.fa.gz", "grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa"}
PAF = {("hap1", "hap2"): P4 / "03_genetic_context/direct_haplotype_validation/p3b-direct-hap1-hap2-v1/alignment/hap1_to_hap2.paf.gz"}
CHAIN = {h: Z.parent / f"annotation/liftover/GRCh38_to_KOREF1_HAP{h[-1]}.over.chain.gz" for h in ("hap1", "hap2")}
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; OP = re.compile(r"(\d+)([=XID])")
HC = {g: set(pysam.FastaFile(str(FA[g])).references) for g in FA}
def seq(g, c): return np.frombuffer(pysam.FastaFile(str(FA[g])).fetch(c).upper().encode(), dtype="S1") if c in HC[g] else np.frombuffer(b"NN", dtype="S1")
def cpg(s): return np.where((s[:-1] == b"C") & (s[1:] == b"G"))[0]
def paf(q, t, c):
    """same-chromosome primary alignments (MAPQ >= 20, >= 100 kb): position of every aligned base of q on t and back"""
    Q = None
    for l in gzip.open(PAF[q, t], "rt"):
        f = l.split("\t", 12)
        if f[0] != c or f[5] != c or int(f[11]) < 20 or int(f[3]) - int(f[2]) < 100_000 or "tp:A:P" not in f[12]: continue
        if Q is None: Q, T = np.full(int(f[1]) + 1, -1, np.int32), np.full(int(f[6]) + 1, -1, np.int32)
        cg = re.search(r"cg:Z:(\S+)", f[12])[1]; a = int(f[2]) if f[4] == "+" else int(f[3]); b = int(f[7]); d = 1 if f[4] == "+" else -1
        for n, o in OP.findall(cg):
            n = int(n)
            if o in "=X":
                x = np.arange(a, a + n) if d == 1 else np.arange(a - 1, a - n - 1, -1); y = np.arange(b, b + n); k = (Q[x] < 0) & (T[y] < 0); Q[x[k]] = y[k]; T[y[k]] = x[k]; a += d * n; b += n
            elif o == "I": a += d * n
            else: b += n
    return (Q, T) if Q is not None else (None, None)
def chain(h, c, nq, nt):
    """same thing from the released GRCh38-to-KOREF1 chain (same chromosome, highest score first)"""
    Q, T = np.full(nq + 1, -1, np.int32), np.full(nt + 1, -1, np.int32); C = []; hd = None
    for l in gzip.open(CHAIN[h], "rt"):
        f = l.split()
        if not f: continue
        if f[0] == "chain":
            hd = None
            if f[2] == c and f[7] == c: hd = f; C.append((int(f[1]), f, []))
        elif hd is not None: C[-1][2].append([int(x) for x in f])
    for _, f, B in sorted(C, key=lambda v: -v[0]):
        b = int(f[5]); a = int(f[10]); rev = f[9] == "-"; L = int(f[8])
        for v in B:
            n = v[0]; y = np.arange(b, b + n); x = np.arange(a, a + n); x = L - 1 - x if rev else x; k = (Q[x] < 0) & (T[y] < 0); Q[x[k]] = y[k]; T[y[k]] = x[k]; b += n; a += n
            if len(v) == 3: b += v[1]; a += v[2]
    return (Q, T) if C else (None, None)
def status(p, M, t):
    """p CpG positions, M map to the other sequence, t its sequence: 2 CpG, 1 both bases aligned next to each other but no CpG, 0 other (not aligned or within an indel)"""
    if M is None: return np.zeros(len(p), np.int8)
    x, y = M[p], M[p + 1]; ok = (x >= 0) & (y >= 0) & (np.abs(x - y) == 1); lo = np.minimum(x, y); r = np.zeros(len(p), np.int8); i = np.where(ok)[0]; r[i] = np.where((t[lo[i]] == b"C") & (t[lo[i] + 1] == b"G"), 2, 1); return r
def ont(h, c, p, L):
    m, n = np.zeros(L + 2, np.int32), np.zeros(L + 2, np.int32)
    for f in glob.glob(str(P4 / f"02_allelic_effects/methyl_ont/p1-ont-duplex-dualref-v1/pileup/*/hap{h}ref/{c}.hp{h}.cpg.bedmethyl")):
        d = pd.read_csv(f, sep="\t", header=None, usecols=[1, 3, 9, 11]); d = d[d[3] == "m"]; np.add.at(m, d[1].values, d[11].values); np.add.at(n, d[1].values, d[9].values)
    return m[p] + m[p + 1], n[p] + n[p + 1]
def one(c):
    s = {g: seq(g, c) for g in FA}; o = {}; pg = cpg(s["grch38"]); o["g_pos"] = pg; mp = {}
    for h in ("hap1", "hap2"):
        Q, T = chain(h, c, len(s[h]), len(s["grch38"])) if c in HC[h] else (None, None); mp[h] = (Q, T); o[f"g_{h}"] = status(pg, T, s[h])
        if T is not None:      # the base pair that replaces the CpG
            i = np.where(o[f"g_{h}"] == 1)[0]; x, y = T[pg[i]], T[pg[i] + 1]; lo = np.minimum(x, y); z = np.zeros(len(pg), "S2"); z[i] = np.char.add(s[h][lo], s[h][lo + 1]); o[f"g_{h}_b"] = z
    Q, T = paf("hap1", "hap2", c)
    for k, h, M, other in ((1, "hap1", Q, "hap2"), (2, "hap2", T, "hap1")):
        p = cpg(s[h]); m, n = ont(k, c, p, len(s[h])); q = mp[h][0]; o.update({f"{h}_pos": p, f"{h}_grch38": status(p, q, s["grch38"]), f"{h}_other": status(p, M, s[other]), f"{h}_aln": (q[p] >= 0) if q is not None else np.zeros(len(p), bool), f"{h}_m": m, f"{h}_n": n, f"{h}_opos": M[p] if M is not None else np.full(len(p), -1)})
    np.savez_compressed(A / f"work/cpg_{c}.npz", **o); return c, len(pg), len(o["hap1_pos"]), len(o["hap2_pos"])
if __name__ == "__main__":
    with Pool(23) as P:      # chrX has no paternal copy
        for r in P.imap_unordered(one, CH): print(*r, flush=True)
