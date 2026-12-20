"""HiFi reads of disease genes with near-identical copies: the KOREF1 copy each read comes from, and the copy it is placed on in GRCh38 and CHM13.
Loci: every KOREF1 tile that lands on (or comes from) the gene or its copy on either reference. Output: work/medical/hifi_<gene>.tsv, hifi_<gene>.<ref>.bam"""
import collections, re, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; MM = "/path/to/conda/envs/ribotin/bin/minimap2"
BAM = R / "20_Projects/P1_TTAGGA_Resource/analyses/06_NucFlag_Minimap2Secphase_HapChr46_Evaluation/corrected_bam/HiFi_minimap2_lrhqae_secphase/KOREF_FinalASM.Diploid.HiFi_1kb_QV20.minimap2_lrhqae.secphase_corrected.primary.bam"
REF = {"grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa.gz"}
t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0); T = {k: pd.read_pickle(W / f"tiles.{k}.pkl") for k in REF}; b = pysam.AlignmentFile(str(BAM)); print(b.references[:2], b.references[-2:])
name = lambda h, c: next(n for n in b.references if c in re.split(r"[_#.]", n) and re.search(rf"(hap|h){h}\b|(hap|h){h}$|(hap|h){h}[_#.]|{'pat' if h == 1 else 'mat'}", n, re.I))
GENES = {"PMS2": 1, "KMT2C": 1, "SMN1": 1}; src = {}; fq = open(W / "hifi_all.fq", "w"); done = set()
for g in GENES:
    S = set()
    for k in REF:
        c, s, e = re.match(r"(\S+):(\d+)-(\d+)", t.loc[g, "pos_" + k]).groups(); s, e = int(s), int(e); x = T[k]
        for _ in range(2 if g != "KMT2C" else 1):
            y = x[(x.tc == c) & (x.ts < e) & (x.te > s)]; S |= set(zip(y.h, y.c, y.i))
    if g != "KMT2C":   # the copy: KOREF1 tiles whose sequence lands on the paralogue on the references
        par = {"PMS2": {"grch38": ("chr7", 6735000, 6775000), "chm13": ("chr7", 6850000, 6890000)}, "SMN1": {"grch38": ("chr5", 70040000, 70085000), "chm13": ("chr5", 70795000, 70845000)}}[g]
        for k, (c, s, e) in par.items(): y = T[k]; y = y[(y.tc == c) & (y.ts < e) & (y.te > s)]; S |= set(zip(y.h, y.c, y.i))
    L = []
    for h, c, i in sorted(S):
        if L and L[-1][:2] == [h, c] and i - L[-1][3] <= 15000: L[-1][3] = i + 5000
        else: L.append([h, c, i, i + 5000])
    print(g, [(h, c, s, e, round((e - s) / 1e3)) for h, c, s, e in L])
    for h, c, s, e in L:
        n = 0
        for r in b.fetch(name(int(h[1]), c), s, e):
            if r.flag & 0x900 or min(r.reference_end, e) - max(r.reference_start, s) < 3000: continue
            n += 1; src.setdefault(r.query_name, (g, h, c, r.reference_start, r.reference_end, r.mapping_quality, r.get_tag("NM") if r.has_tag("NM") else -1))
            if r.query_name not in done and r.query_sequence: done.add(r.query_name); fq.write(f">{r.query_name}\n{r.get_forward_sequence()}\n")
        print("  ", h, c, s, e, "reads", n)
fq.close(); d = pd.DataFrame([(k, *v) for k, v in src.items()], columns="read gene hap chrom start end mapq nm".split()).set_index("read")
for k, f in REF.items():
    p = subprocess.run(f"{MM} -t 120 -ax map-hifi --secondary=no --eqx {f} {W}/hifi_all.fq", shell=True, capture_output=True, text=True).stdout; (W / f"hifi.{k}.sam").write_text(p); pysam.sort("-@", "8", "-o", str(W / f"hifi.{k}.bam"), str(W / f"hifi.{k}.sam")); pysam.index(str(W / f"hifi.{k}.bam")); (W / f"hifi.{k}.sam").unlink()
    for r in pysam.AlignmentFile(str(W / f"hifi.{k}.bam")):
        if r.flag & 0x900 or r.is_unmapped: continue
        d.loc[r.query_name, [f"{k}_chrom", f"{k}_start", f"{k}_end", f"{k}_mapq", f"{k}_nm"]] = [r.reference_name, r.reference_start, r.reference_end, r.mapping_quality, r.get_tag("NM")]
d.to_csv(W / "hifi_reads.tsv", sep="\t"); print(len(d))
for g, x in d.groupby("gene"):
    x = x.assign(K=x.hap + ":" + x.chrom + ":" + (x.start // 100000 / 10).astype(str)); 
    for k in REF: print(g, k); print(pd.crosstab(x.K, x[f"{k}_chrom"].astype(str) + ":" + (x[f"{k}_start"] // 100000 / 10).astype(str)).to_string())
