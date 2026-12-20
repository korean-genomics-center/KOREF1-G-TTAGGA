"""KOREF1 sequence (runs >= 300 bp) with no aligned base in GRCh38 and in CHM13 (5-kb tiles), inside or within 5 kb of genes: CpG number, ONT 5mC and distance to the transcription start.
Output: work/medical/koref1_only.tsv"""
import collections, re, gzip
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; CG = re.compile(r"(\d+)([MIDNSHP=X])")
t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0); st = pd.read_csv(W / "mane.tsv", sep="\t", names="gene tx chrom start end strand len".split()).drop_duplicates("gene").set_index("gene").strand
def load(k):
    d = collections.defaultdict(list)
    for l in open(W / f"tiles.{k}.paf"):
        f = l.rstrip("\n").split("\t"); h, c, i = f[0].split("|"); cg = next(x for x in f[12:] if x.startswith("cg:Z:"))[5:]; i = int(i); L = int(f[1]); q = int(f[2]) if f[4] == "+" else int(f[3])
        for n, o in CG.findall(cg):
            n = int(n)
            if o in "M=X":
                if f[4] == "+": d[h, c].append((i + q, i + q + n)); q += n
                else: d[h, c].append((i + q - n, i + q)); q -= n
            elif o == "I": q += n if f[4] == "+" else -n
    return d
with Pool(2) as P: G, C = P.map(load, ["grch38", "chm13"])
out = []
for h, H in (("h1", "hap1"), ("h2", "hap2")):
    loc = t["pos_" + H].str.extract(r"(\S+):(\d+)-(\d+)"); loc.columns = ["c", "s", "e"]; loc = loc.dropna(); loc[["s", "e"]] = loc[["s", "e"]].astype(int)
    iso = {g: x for g, x in loc.iterrows()}
    for ch in sorted({c for hh, c in G if hh == h}):
        f = A / f"work/cpg_{ch}.npz"
        if not f.exists(): continue
        z = np.load(f)
        if H + "_pos" not in z: continue
        pos, m, n = z[H + "_pos"], z[H + "_m"], z[H + "_n"]; L = max(max(b for _, b in G[h, ch]), max(b for _, b in C[h, ch])) + 1; cov = np.zeros(L + 1, np.int32)
        for d in (G, C):
            a = np.array(d[h, ch]); np.add.at(cov, a[:, 0], 1); np.add.at(cov, a[:, 1], -1)
        e = np.flatnonzero(np.diff(np.concatenate([[0], (np.cumsum(cov) == 0).astype(np.int8), [0]]))); s, e = e[::2], e[1::2]
        g = loc[loc.c == ch].sort_values("s"); k = e - s >= 300; s, e = s[k], e[k]
        for gene, r in g.iterrows():
            q = np.flatnonzero((e > r.s - 5000) & (s < r.e + 5000))
            for j in q:
                i = slice(*np.searchsorted(pos, [s[j], e[j]])); v = n[i] >= 5; fr = 100 * m[i][v] / n[i][v]; up = (r.s if st.get(gene) == "+" else r.e); mid = (s[j] + e[j]) / 2
                out.append((gene, H, ch, s[j], e[j], e[j] - s[j], len(pos[i]), int(v.sum()), round(fr.mean(), 1) if v.any() else np.nan, round((mid - up) * (1 if st.get(gene) == "+" else -1) / 1000, 1)))
d = pd.DataFrame(out, columns="gene hap chrom start end len cpg measured m5C kb_from_TSS".split()); d.to_csv(W / "koref1_only.tsv", sep="\t", index=False); print(len(d), d.gene.nunique())
