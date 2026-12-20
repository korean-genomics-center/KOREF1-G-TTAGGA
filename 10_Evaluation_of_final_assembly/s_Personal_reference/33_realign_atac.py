"""Independent check of the ATAC-seq row of Figure 6A. Read pairs that lie on KOREF1 sequence without a counterpart (work/unaligned_*.tsv) are aligned to GRCh38 and T2T-CHM13 with the settings of the KOREF1 run
(bowtie2 2.5.5 --very-sensitive --no-mixed --no-discordant -X 2000), and the score of the pair is compared with its score on KOREF1. Control: pairs from random windows outside these intervals.
Output: results/atac_realigned.tsv"""
import glob, collections, subprocess, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify/atac"; R = A.parents[3]; BT = "/path/to/conda/envs/wgbs/bin/bowtie2"; REF = ("grch38", "chm13")
IX = {"grch38": W / "grch38", "chm13": R / "Resources/ReferenceGenome/CHM13/bowtie2_index/chm13v2.0"}
B = [(b, h) for h in (1, 2) for b in sorted(glob.glob(str(R / f"20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects/atac/p1-atac-asca-koref-dualref-v1/dedup/hap{h}ref/*.bam")))]
U = {k: pd.read_csv(A / f"work/unaligned_{k}.tsv", sep="\t") for k in REF}; CT = str.maketrans("ACGTN", "TGCAN")
def windows(h):
    f = pysam.AlignmentFile(next(b for b, x in B if x == h)); rng = np.random.default_rng(h); out = []; sp = {c: np.concatenate([U[k][(U[k].hap == f"hap{h}") & (U[k].chrom == c)][["start", "end"]].to_numpy() for k in REF]) for c in [f"chr{i}" for i in range(1, 23)]}
    while len(out) < 12000:
        c = f"chr{rng.integers(1, 23)}"; s = int(rng.integers(10000, f.get_reference_length(c) - 20000)); 
        if not ((sp[c][:, 0] < s + 4000) & (sp[c][:, 1] > s - 2000)).any(): out.append((c, s, s + 2000))
    return out
def extract(a):
    b, h = a; f = pysam.AlignmentFile(b); P = {}; n = collections.Counter(); J = [(c, s, e, i) for i, k in enumerate(REF) for c, s, e in U[k][U[k].hap == f"hap{h}"][["chrom", "start", "end"]].itertuples(index=False)] + [(c, s, e, 2) for c, s, e in windows(h)]
    for c, s, e, i in J:
        got = {}; ins = collections.Counter()
        for r in f.fetch(c, max(0, s - 2100), e + 2100):
            if r.mapping_quality < 30 or r.flag & 0x904: continue
            got.setdefault(r.query_name, [None, None])[int(r.is_read2)] = r; ins[r.query_name] += s <= r.reference_start < e
        for q, m in ins.items():
            if not m: continue
            n[i, "reads"] += m; x, y = got[q]
            if x is None or y is None: n[i, "no mate"] += m; continue
            if q not in P: P[q] = [0, 0, 0, x.get_tag("AS") + y.get_tag("AS"), *[(r.get_forward_sequence(), "".join(chr(v + 33) for v in r.get_forward_qualities())) for r in (x, y)]]
            P[q][i] += m
    o = W / f"{h}_{Path(b).stem}.fq"
    with open(o, "w") as w:
        for q, (u, v, t, s, x, y) in P.items():
            for z in (x, y): w.write(f"@{q}|{u}|{v}|{t}|{s}\n{z[0]}\n+\n{z[1]}\n")
    return h, n, str(o)
if __name__ == "__main__":
    with Pool(18) as p: E = p.map(extract, B, chunksize=1)
    tot = collections.Counter()
    for h, n, _ in E:
        for k, v in n.items(): tot[(h,) + k] += v
    print(dict(tot), flush=True); rows = []
    for ri, k in enumerate(REF):
        for h in (1, 2):
            fq = ",".join(o for x, _, o in E if x == h); C = collections.Counter(); q = subprocess.Popen(f"{BT} -x {IX[k]} --very-sensitive --no-mixed --no-discordant -X 2000 -p 96 --no-hd --interleaved {fq}", shell=True, stdout=subprocess.PIPE, text=True); prev = None
            for l in q.stdout:
                f = l.split("\t", 12); r = (f[0], int(f[1]), int(f[4]), next((int(z[5:]) for z in l.rstrip("\n").split("\t")[11:] if z.startswith("AS:i:")), None))
                if prev is None: prev = r; continue
                assert prev[0] == r[0]; _, u, v, t, s = r[0].rsplit("|", 4); m = (int(u), int(v))[ri]; s = int(s); x = None if r[1] & 4 or prev[1] & 4 else prev[3] + r[3]; g = "no alignment" if x is None else "lower score" if x < s else "equal score" if x == s else "higher score"; lo = "" if x is None else " MAPQ>=30" if min(prev[2], r[2]) >= 30 else " MAPQ<30"
                if m: C["unmatched", g + lo] += m; 
                if x is not None and m and s - x >= 20: C["unmatched", "(lower by >=20)"] += m
                if int(t): C["control", g + lo] += int(t)
                if x is not None and int(t) and s - x >= 20: C["control", "(lower by >=20)"] += int(t)
                prev = None
            assert q.wait() == 0
            for (a, g), v in sorted(C.items()): rows.append((k, h, a, g, v))
    d = pd.DataFrame(rows, columns="genome haplotype set result reads".split()); d.to_csv(A / "results/atac_realigned.tsv", sep="\t", index=False); print(d.pivot_table(index=["genome", "set", "result"], columns="haplotype", values="reads").to_string())
