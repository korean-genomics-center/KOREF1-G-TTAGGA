#!/usr/bin/env python3
"""KOREF1 mtDNA against rCRS: variants (rCRS and KOREF1 coordinates, gene, protein effect), depth and minor alleles from HiFi reads."""
import gzip, subprocess, collections
from pathlib import Path
from Bio import Align, SeqIO
from Bio.Data.CodonTable import unambiguous_dna_by_id
import pysam
A = Path(__file__).resolve().parent.parent; W, O = A / "work", A / "results"; rd = lambda p: str(next(SeqIO.parse(p, "fasta")).seq).upper()
K, C = rd(W / "mt.fa"), rd(W / "rcrs.fa"); L = len(K); OFF = C.index(K[:40]); Crot = C[OFF:] + C[:OFF]; print("KOREF1", L, "rCRS", len(C), "KOREF1 base 1 = rCRS", OFF + 1)
al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-1).align(Crot, K)[0]; r = lambda i: (i + OFF) % len(C) + 1
V = []; pr = pk = 0
for (a, b), (c, d) in zip(*al.aligned):
    a, b, c, d = map(int, (a, b, c, d))
    if a > pr or c > pk: V.append([r(pr), Crot[pr:a] or "-", K[pk:c] or "-", pk + 1])
    for i in range(b - a):
        if Crot[a + i] != K[c + i]: V.append([r(a + i), Crot[a + i], K[c + i], c + i + 1])
    pr, pk = b, d
x = [v for v in V if v[0] == 310]; assert len(x) == 2 and K[16254] == "G"; V = [v for v in V if v[0] != 310 and v[0] != 489] + [["309.1", "-", "C", 16302], ["315.1", "-", "C", 16309]] + [v for v in V if v[0] == 489]      # the two extra C of the poly-C tract, named as usual (haplogrep gives the same)
G = []
for l in gzip.open(A.parent.parent / "docs/revision_R1/ZENODO_KOREF1_release/release/annotation/genes/KOREF1_MT.genes.gff3.gz", "rt"):
    f = l.rstrip().split("\t")
    if len(f) > 8 and f[2] == "gene": a = dict(x.split("=", 1) for x in f[8].split(";")); G.append([a["gene_name"], int(f[3]), int(f[4]), f[6], a["gene_biotype"]])
(O / "genes.tsv").write_text("gene\tstart\tend\tstrand\ttype\n" + "".join("\t".join(map(str, g)) + "\n" for g in G))
tab = unambiguous_dna_by_id[2]; tr = lambda s: "".join("*" if s[i:i + 3] in tab.stop_codons else tab.forward_table.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3)); rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
for v in V:
    g = [x for x in G if x[1] <= v[3] <= x[2]]; v.append(",".join(x[0] for x in g) or "non-coding"); e = []
    for x in g:
        if x[4] == "protein_coding" and len(v[1]) == len(v[2]) == 1 and "-" not in (v[1], v[2]):
            k = K[x[1] - 1:x[2]]; q = list(k); q[v[3] - x[1]] = v[1]; q = "".join(q); i = (v[3] - x[1]) if x[3] == "+" else x[2] - v[3]; p, o = (tr(q), tr(k)) if x[3] == "+" else (tr(rc(q)), tr(rc(k))); n = i // 3
            e.append(f"{x[0]}:" + ("synonymous" if p[n:n + 1] == o[n:n + 1] else f"p.{p[n]}{n + 1}{o[n]}"))
    v.append(",".join(e) or "-")
(O / "variants_vs_rCRS.tsv").write_text("rCRS_pos\trCRS\tKOREF1\tKOREF1_pos\tgene\teffect\n" + "".join("\t".join(map(str, v)) + "\n" for v in V)); print(len(V), "variants"); print((O / "variants_vs_rCRS.tsv").read_text())
# KOREF1 sequence in rCRS orientation (start at rCRS 1) for haplogrep
m = {}; [m.__setitem__(a + i, c + i) for (a, b), (c, d) in zip(*al.aligned) for i in range(b - a)]; s = int(m[len(C) - OFF]); (W / "mt_rcrs_start.fa").write_text(">KOREF1\n" + K[s:] + K[:s] + "\n")
# depth and minor alleles on the circle (doubled reference folded back)
bam = pysam.AlignmentFile(W / "hifi.bam"); N = [collections.Counter() for _ in range(L)]; reads = collections.Counter(); ln = []
for x in bam:
    if x.is_unmapped or x.is_supplementary or x.mapping_quality < 0: continue
    if x.query_alignment_length < .8 * x.query_length or x.get_tag("NM") > .01 * x.query_alignment_length: reads["dropped"] += 1; continue      # nuclear copies, chimeras
    reads[x.query_name[-1]] += 1; ln.append(x.query_alignment_length); q, qq = x.query_sequence, x.query_qualities
    for i, j in x.get_aligned_pairs():
        if j is None: continue
        if i is None: N[j % L]["del"] += 1
        elif qq is None or qq[i] >= 20: N[j % L][q[i]] += 1
        else: N[j % L]["low"] += 1
(O / "read_classes.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in sorted(reads.items()))); ln.sort(); print("reads used", dict(reads), "median aligned length", ln[len(ln) // 2], "full circle", sum(x >= L - 50 for x in ln))
with open(O / "depth_alleles_hifi.tsv", "w") as f:
    f.write("pos\tdepth\tmajor\tminor\tminor_fraction\tdel_fraction\n"); het = []
    for p, n in enumerate(N, 1):
        t = sum(n[b] for b in "ACGT"); dp = t + n["del"] + n["low"]; o = sorted("ACGT", key=lambda b: -n[b]); mf = n[o[1]] / t if t else 0; f.write(f"{p}\t{dp}\t{o[0]}\t{o[1]}\t{mf:.4f}\t{n['del'] / max(dp, 1):.4f}\n")
        if o[0] != K[p - 1]: print("assembly differs from majority at", p, K[p - 1], dict(n))
        if mf >= .02: het.append((p, dict(n), round(mf, 3)))
d = sorted(sum(n.values()) for n in N); print("depth min/median/max", d[0], d[L // 2], d[-1]); print("minor allele >=2%:", het[:30], len(het)); print("GC", round(100 * sum(K.count(b) for b in "GC") / L, 1))
