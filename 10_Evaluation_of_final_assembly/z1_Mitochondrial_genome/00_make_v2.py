#!/usr/bin/env python3
"""Version 2 of the KOREF1 mitochondrial genome (2026-12-15).
1. Sequence: position 14,533 (rCRS 15110) A -> G, the allele of 98% of the HiFi reads. The result is identical to the primary circular contig ptg000006c; version 1 was the alternate contig atg000006l.
2. Annotation: the boundaries of all 37 genes follow the rCRS record NC_012920.1 (8 genes change; MT-ATP6 gains its first 126 bp).
Sources are only read. Output: results/v2/ (FASTA, GFF3 with indexes, GenBank feature table, change list)."""
import gzip, hashlib, re
from pathlib import Path
import pysam
from Bio import Align, SeqIO
from Bio.Data.CodonTable import unambiguous_dna_by_id
A = Path(__file__).resolve().parent.parent; O = A / "results/v2"; O.mkdir(parents=True, exist_ok=True); R = Path("/path/to/KOREF"); M = R / "Results/KOREF_Assembly/Final_Assembly/Mitochondria_Assembly"
rd = lambda p: str(next(SeqIO.parse(p, "fasta")).seq).upper(); rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
V1 = rd(M / "final_mitogenome.fasta"); C = rd(R / "Resources/Tools/haplogrep3/trees/phylotree-fu-rcrs/1.2/rcrs.fasta"); assert len(V1) == 16570 and V1[14532] == "A"
K = V1[:14532] + "G" + V1[14533:]; P = {r.id: str(r.seq).upper() for r in SeqIO.parse(M / "final_mitogenome_choice/all_mitogenomes.rotated.fa", "fasta")}; assert K == next(v for k, v in P.items() if k.startswith("ptg000006c"))
fa = O / "KOREF1_MT.fa"; fa.write_text(">chrM\n" + "\n".join(K[i:i + 60] for i in range(0, len(K), 60)) + "\n"); pysam.tabix_compress(str(fa), str(fa) + ".gz", force=True); fa.unlink(); pysam.faidx(str(fa) + ".gz")
# rCRS position -> KOREF1 position
al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-1).align(C[576:] + C[:576], K)[0]; m = {(a + i + 576) % 16569 + 1: c + i + 1 for (a, b), (c, d) in zip(*al.aligned) for i in range(b - a)}; m = {int(k): int(v) for k, v in m.items()}
AL = dict(COX1="CO1", COX2="CO2", COX3="CO3", CYTB="CYB"); N, cur = {}, None
for l in open(A / "work/NC_012920.ft"):
    f = l.rstrip("\n").split("\t")
    if len(f) == 3 and f[2] == "gene": cur = sorted(int(re.sub(r"\D", "", x)) for x in f[:2])
    elif len(f) == 5 and f[3] == "gene" and cur: g = re.sub("^TRN", "T", f[4].replace("MT-", "")); N["MT-" + AL.get(g, g)] = (m[cur[0]], m[cur[1]]); cur = None
assert len(N) == 37
tab = unambiguous_dna_by_id[2]; aa = lambda s: "".join("*" if s[i:i + 3] in tab.stop_codons else tab.forward_table[s[i:i + 3]] for i in range(0, len(s) - 2, 3))
src = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1"; old = "/path/to/KOREF/portal_release/releases/korefome-mt-v1/assemblies/KOREF1_MT/annotation/genes.gff3.gz"
H, F, T, ch = [], [], [], []
for l in gzip.open(old, "rt"):
    if l[0] == "#": H.append(l); continue
    f = l.rstrip("\n").split("\t"); g = re.search(r"gene_name=([^;]+)", f[8])[1]; a, b = N[g]; o = (int(f[3]), int(f[4]))
    if f[2] == "gene" and o != (a, b): ch.append((g, *o, a, b, f[6]))
    f[3], f[4] = str(a), str(b); part = (b - a + 1) % 3
    if f[2] == "CDS":
        s = K[a - 1:b] if f[6] == "+" else rc(K[a - 1:b]); s += "A" * (-len(s) % 3); p = aa(s); assert p[-1] == "*" and "*" not in p[:-1] and s[:3] in tab.start_codons + ["ATA", "ATT"], (g, p[-3:], s[:3])
        if part: f[8] += ";note=stop%20codon%20completed%20by%20polyadenylation"
        ref = next(k for k in N if k == g); print(g, a, b, f[6], f"{len(p) - 1} aa", "stop completed by polyA" if part else "")
    F.append(f); prod = re.search(r"product=([^;]+)", f[8])[1].replace("%20", " "); x, y = (a, b) if f[6] == "+" else (b, a)
    T.append(f"{x}\t{y}\t{f[2]}\n" + (f"\t\t\tgene\t{g[3:]}\n" if f[2] == "gene" else f"\t\t\tproduct\t{prod}\n") + (f"\t\t\ttransl_table\t2\n" if f[2] == "CDS" else "") + (f"\t\t\ttransl_except\t(pos:{b if part == 1 else f'{b - 1}..{b}'},aa:TERM)\n\t\t\tnote\tTAA stop codon is completed by the addition of 3' A residues to the mRNA\n" if f[2] == "CDS" and part else ""))
F.sort(key=lambda f: int(f[3])); g = O / "KOREF1_MT.genes.gff3"; g.write_text("".join(H) + "".join("\t".join(f) + "\n" for f in F)); pysam.tabix_compress(str(g), str(g) + ".gz", force=True); g.unlink(); pysam.tabix_index(str(g) + ".gz", preset="gff", force=True)
(O / "KOREF1_MT.v2.tbl").write_text(">Feature chrM\n" + "".join(T)); (O / "KOREF1_MT.v2.fsa").write_text(">chrM [organism=Homo sapiens] [location=mitochondrion] [topology=circular] [completeness=complete] [mgcode=2]\n" + "\n".join(K[i:i + 60] for i in range(0, len(K), 60)) + "\n")
(O / "CHANGES_v1_to_v2.tsv").write_text("item\tstrand\tv1\tv2\nsequence, position 14533 (rCRS 15110)\t+\tA\tG\n" + "".join(f"{g} gene boundaries\t{s}\t{a}-{b}\t{c}-{d}\n" for g, a, b, c, d, s in ch))
print((O / "CHANGES_v1_to_v2.tsv").read_text()); print("sha256 of the sequence", hashlib.sha256(K.encode()).hexdigest(), "length", len(K), "features", len(F))
