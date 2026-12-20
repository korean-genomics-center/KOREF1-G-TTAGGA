"""Disease genes whose copies or sequence differ between KOREF1, GRCh38 and CHM13. Output: work/medical/gene_table.tsv
cn_* = intron-containing copies with >=95% of the MANE transcript at >=97% identity; G_h1/G_h2/C_h1/C_h2 = KOREF1 sequence (5-kb tiles) placed on the gene body divided by gene length; *_foreign = tiles whose KOREF1 neighbours lie elsewhere."""
import collections, gzip, re
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]
m = pd.read_csv(W / "mane.tsv", sep="\t", names="gene tx chrom start end strand len".split()).drop_duplicates("gene").set_index("gene")
def copies(k):
    d = collections.defaultdict(list)
    for l in open(W / f"mane.{k}.paf"):
        f = l.split("\t"); q, n = int(f[1]), int(f[3]) - int(f[2]); g, t = f[0].split("|"); span = int(f[8]) - int(f[7]); d[g].append((n / q, int(f[9]) / int(f[10]), span, f[5], int(f[7]), int(f[8]), f[4], int(f[9])))
    return d
C = {k: copies(k) for k in ("grch38", "chm13", "hap1", "hap2")}; rows = []
for g, r in m.iterrows():
    o = [g, r.chrom, r.start, r.end]
    for k in C:
        v = [x for x in C[k].get(g, []) if x[0] >= .95 and x[1] >= .97 and (x[2] > .3 * (r.end - r.start))]; b = max(C[k].get(g, [(0, 0, 0, "", 0, 0, "", 0)]), key=lambda x: (x[7], -abs(x[2] - (r.end - r.start)))); o += [len(v), b[2], f"{b[3]}:{b[4]}-{b[5]}", round(100 * b[0] * b[1], 2)]
    rows.append(o)
t = pd.DataFrame(rows, columns=["gene", "chrom", "start", "end"] + [f"{a}_{k}" for k in C for a in ("cn", "span", "pos", "id")]).set_index("gene")
def tiles(k):
    q = []
    for l in open(W / f"tiles.{k}.paf"):
        f = l.split("\t", 17); h, c, i = f[0].split("|"); q.append((h, c, int(i), f[5], int(f[7]), int(f[8]), int(f[11]), int(f[3]) - int(f[2]), int(f[12][5:]) if f[12].startswith("NM") else 0))
    d = pd.DataFrame(q, columns="h c i tc ts te mq al nm".split()).sort_values("al").drop_duplicates(["h", "c", "i"], keep="last").sort_values(["h", "c", "i"]); out = []
    for _, x in d.groupby(["h", "c"]):
        n = len(x); tc, ts = x.tc.to_numpy(), x.ts.to_numpy(); home = np.zeros(n, bool)
        for s in (slice(0, None),):
            for o in range(1, 21):
                home[o:] |= (tc[o:] == tc[:-o]) & (np.abs(np.abs(ts[o:] - ts[:-o]) - o * 5000) < 30000); home[:-o] |= (tc[o:] == tc[:-o]) & (np.abs(np.abs(ts[o:] - ts[:-o]) - o * 5000) < 30000)
        # a tile is at home when at least half of its 40 neighbours lie within 400 kb of it
        k40 = np.array([((tc[max(0, j - 20):j + 21] == tc[j]) & (np.abs(ts[max(0, j - 20):j + 21] - ts[j]) < 4e5)).mean() for j in range(n)]); y = x.assign(home=k40 >= .5); out.append(y)
    return pd.concat(out)
for k, K in (("grch38", "G"), ("chm13", "C")):
    d = tiles(k); d.to_pickle(W / f"tiles.{k}.pkl"); print(k, len(d), "not at home", (~d.home).sum(), flush=True)
    by = {(h, c): (x.ts.to_numpy(), x.te.to_numpy(), x.home.to_numpy(), x.mq.to_numpy()) for (h, c), x in d.sort_values("ts").groupby(["h", "tc"])}; cols = {f"{K}_{a}": [] for a in ("h1", "h2", "foreign1", "foreign2", "mq0")}
    for g, r in t.iterrows():
        if K == "G": c, s, e = r.chrom, r.start, r.end
        else:
            z = re.match(r"(\S+):(\d+)-(\d+)", r.pos_chm13); c, s, e = (z[1], int(z[2]), int(z[3])) if z else ("", 0, 1)
        q0 = []
        for j, h in ((1, "h1"), (2, "h2")):
            v = by.get((h, c))
            if v is None: cols[f"{K}_{h}"].append(0); cols[f"{K}_foreign{j}"].append(0); continue
            a, b = np.searchsorted(v[0], [s - 200000, e]); ov = np.minimum(v[1][a:b], e) - np.maximum(v[0][a:b], s); p = ov > 0; cols[f"{K}_{h}"].append(round(ov[p].sum() / max(1, e - s), 2)); cols[f"{K}_foreign{j}"].append(round(ov[p & ~v[2][a:b]].sum() / max(1, e - s), 2)); q0 += list(v[3][a:b][p] == 0)
        cols[f"{K}_mq0"].append(round(np.mean(q0), 2) if q0 else 0)
    for c, v in cols.items(): t[c] = v
t.to_csv(W / "gene_table.tsv", sep="\t"); print(len(t))
