"""SMN1/SMN2: every HiFi and Iso-Seq read that contains exon 7 is typed by c.840 (C = SMN1, T = SMN2), independent of any alignment, and compared with the copy on which each reference places it.
KMT2C: depth along the gene on GRCh38 and CHM13, own and foreign reads, and positions where foreign reads alone make a variant (>=20% of reads, MAPQ >= 20)."""
import collections, gzip, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; d = pd.read_csv(W / "hifi_reads.tsv", sep="\t", index_col=0); t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0)
MM = "/path/to/conda/envs/ribotin/bin/minimap2"; C = str.maketrans("ACGT", "TGCA"); rc = lambda s: s.translate(C)[::-1]; E7 = {"SMN1": "GGTTTCAGACAAAATCAAAAAG", "SMN2": "GGTTTTAGACAAAATCAAAAAG"}
SITE = {"K1": {"SMN1": 72298224, "SMN2": 71658688}, "K2": {"SMN1": 72220558, "SMN2": 71581432}, "grch38": {"SMN1": 70951940, "SMN2": 70076520}, "chm13": {"SMN1": 71408728, "SMN2": 70810795}}
T = {}
for r in pysam.FastxFile(str(W / "hifi_all.fq")):
    s = r.sequence.upper(); k = [g for g, w in E7.items() if w in s or rc(w) in s]
    if len(k) == 1 and r.name in d.index and d.loc[r.name, "gene"] == "SMN1": T[r.name] = k[0]
print("HiFi reads with exon 7", len(T), collections.Counter(T.values()))
# alignment of the same reads to the two KOREF1 haplotypes together with one command, as for the references
K = W / "koref1_chr5.fa"; K.write_text("".join(f">K{h}\n{pysam.FastaFile(str(Z / f'KOREF1_HAP{h}.fa.gz')).fetch('chr5')}\n" for h in (1, 2))); rows = []
with open(W / "smn.fa", "w") as o:
    for r in pysam.FastxFile(str(W / "hifi_all.fq")):
        if r.name in T: o.write(f">{r.name}\n{r.sequence}\n")
def score(k, it):
    n = collections.Counter(); q = []
    for name, c, s, e, m in it:
        g = [x for x, p in SITE[c].items() if s <= p <= e]; g = g[0] if g else "elsewhere"; n[T[name], g] += 1; q.append((g == T[name], m))
    ok = sum(a for a, _ in q); print(k, dict(n), f"correct {ok}/{len(q)} = {100 * ok / len(q):.1f}%", "wrong with MAPQ>=10:", sum(not a and m >= 10 for a, m in q)); rows.append((k, len(q), len(q) - ok, *[n[a, b] for a in E7 for b in E7]))
paf = {}
for l in subprocess.run([MM, "-x", "map-hifi", "-c", "--secondary=no", "-t", "32", str(K), str(W / "smn.fa")], capture_output=True, text=True).stdout.splitlines():
    f = l.split("\t")
    if f[0] not in paf or int(f[9]) > paf[f[0]][5]: paf[f[0]] = (f[0], f[5], int(f[7]), int(f[8]), int(f[11]), int(f[9]))
score("KOREF1", [v[:5] for v in paf.values()])
for k in ("grch38", "chm13"): score(k, [(r.query_name, k, r.reference_start, r.reference_end, r.mapping_quality) for r in pysam.AlignmentFile(str(W / f"hifi.{k}.bam")).fetch("chr5") if not r.flag & 0x900 and r.query_name in T])
pd.DataFrame(rows, columns="ref n wrong s1s1 s1s2 s2s1 s2s2".split()).to_csv(W / "smn_hifi.tsv", sep="\t", index=False)
# KMT2C
cds = sorted({(int(x[3]) - 1, int(x[4]), int(re.search(r"exon_number=(\d+)", x[8])[1])) for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "rt") if "gene_name=KMT2C;" in l and "MANE_Select" in l and (x := l.split("\t"))[2] == "exon" and x[0] == "chr7"}); own = set(d[(d.gene == "KMT2C") & (d.chrom == "chr7")].index); out = {}
for k in ("grch38", "chm13"):
    c, s, e = re.match(r"(\S+):(\d+)-(\d+)", t.loc["KMT2C", "pos_" + k]).groups(); s, e = int(s), int(e); D = np.zeros((2, e - s)); b = pysam.AlignmentFile(str(W / f"hifi.{k}.bam"))
    for r in b.fetch(c, s, e):
        if r.flag & 0x900 or r.mapping_quality < 20: continue
        for u, v in r.get_blocks(): D[int(r.query_name not in own), max(0, u - s):max(0, v - s)] += 1
    out[k] = D; f = D[1] > 5; w = np.flatnonzero(f); print(k, "bases with foreign reads", f.sum(), (s + w.min(), s + w.max()) if len(w) else "", "own depth there", np.median(D[0][f]) if f.any() else "", "foreign depth", np.median(D[1][f]) if f.any() else "", "max", D[1].max()); print("  own depth elsewhere", np.median(D[0][~f])); 
    if k == "grch38":
        print("  exons touched", [x[2] for x in cds if f[max(0, x[0] - s):x[1] - s].any()]); n = cx = 0; V = []
        for x in b.pileup(c, s + w.min(), s + w.max(), truncate=True, max_depth=5000, min_mapping_quality=20, min_base_quality=0, stepper="nofilter"):
            v, fo = collections.Counter(), collections.Counter(); N = 0
            for r in x.pileups:
                if r.alignment.flag & 0x900 or r.is_del or r.is_refskip: continue
                z = r.alignment.query_sequence[r.query_position]; v[z] += 1; fo[z] += r.alignment.query_name not in own; N += 1
            for z, j in v.items():
                if N and j / N >= .2 and j >= 8 and v[z] - fo[z] <= .05 * j and fo[z] < .999 * N: V.append((x.reference_pos, z, j, N))
        print("  substitutions carried by foreign reads only", len(V)); print("  in exons", [(p + 1, z, j, N, ex) for p, z, j, N in V for a, bb, ex in cds if a - 2 <= p < bb + 2]); np.save(W / "kmt2c_false.npy", np.array([p - s for p, *_ in V]))
np.savez(W / "kmt2c_depth.npz", **out)
