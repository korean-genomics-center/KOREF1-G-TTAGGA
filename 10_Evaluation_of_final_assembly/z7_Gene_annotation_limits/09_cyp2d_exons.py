#!/usr/bin/env python3
"""Exon origin of every CYP2D copy on both KOREF1 haplotypes (Figure 21C).
Exons of the Ensembl canonical transcripts of CYP2D6 and CYP2D7 (GRCh38, GENCODE v49) are aligned with minimap2 (-x sr) to chr22 windows around the CYP2D genes;
each exon position takes the origin of the gene whose exon aligns with the higher identity. Names come from the final KOREF1 annotation.
Output: results/cyp2d_exons.tsv (haplotype, position, exon, identity to CYP2D6 and CYP2D7, origin)"""
import collections, subprocess
from pathlib import Path
A = Path(__file__).resolve().parent.parent; W = A / "work/cyp2d"; MM = "/path/to/conda/envs/ribotin/bin/minimap2"
WIN = {"paternal": ("hap1_cyp2d.fa", 42_370_000, 42_420_000), "maternal": ("hap2_cyp2d.fa", 40_580_000, 40_615_000)}   # chr22 windows of the two haplotypes (1-based start, end)
# ---- inputs: exons of the Ensembl canonical transcripts and the two windows
import re
RR = A.parents[3]; SAM = MM.replace("minimap2", "samtools"); GC = RR / "Resources/ReferenceGenome/GRCh38/GENCODE_v49"; W.mkdir(parents=True, exist_ok=True); X = []
for l in open(GC / "gencode.v49.primary_assembly.annotation.gff3"):
    if "\texon\t" in l and "Ensembl_canonical" in l and re.search(r"gene_name=CYP2D[67];", l):
        f = l.split("\t"); X.append((f"{f[0]}:{f[3]}-{f[4]}", re.search(r"gene_name=([^;]+)", l)[1] + "_ex" + re.search(r"exon_number=(\d+)", l)[1]))
X.sort(key=lambda x: (x[1].split("_ex")[0], int(x[1].split("_ex")[1]))); (W / "exons.tsv").write_text("".join(f"{a}\t{b}\n" for a, b in X)); assert len(X) == 18
fx = lambda fa, r: "".join(subprocess.run([SAM, "faidx", str(fa), r], capture_output=True, text=True, check=True).stdout.splitlines()[1:])
(W / "exons.fa").write_text("".join(f">{b}\n{fx(GC / 'GRCh38.p14.genome.fa', a)}\n" for a, b in X))
for h, (fa, s0, e0) in enumerate(WIN.values(), 1): (W / fa).write_text(f">chr22:{s0}-{e0}\n" + fx(RR / f"Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta", f"chr22:{s0}-{e0}") + "\n")
rows = []
for hp, (fa, off, _) in WIN.items():
    out = subprocess.run([MM, "-cx", "sr", "--secondary=yes", "-N", "10", "-p", "0.5", str(W / fa), str(W / "exons.fa")], capture_output=True, text=True, check=True).stdout
    best = collections.defaultdict(dict)
    for l in out.splitlines():
        f = l.split("\t"); g, ex = f[0].split("_ex")
        if int(f[9]) / int(f[1]) < .9: continue
        pos = (int(f[7]) // 300) * 300; idn = int(f[9]) / int(f[10])
        k = (pos, int(ex)); best[k][g] = max(best[k].get(g, 0), idn)
    for (pos, ex), v in sorted(best.items()):
        d6, d7 = v.get("CYP2D6", 0), v.get("CYP2D7", 0)
        rows.append((hp, off + pos, ex, round(d6, 3), round(d7, 3), "CYP2D6" if d6 > d7 else ("CYP2D7" if d7 > d6 else "equal")))
with open(A / "results/cyp2d_exons.tsv", "w") as f:
    f.write("haplotype\tposition\texon\tidentity_CYP2D6\tidentity_CYP2D7\torigin\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
for r in rows: print(*r)

# ---- copies: cluster exon positions (gap > 4 kb), name each copy from the annotation, mark the ones initially labelled unknown likely coding
import re, gzip
import pandas as pd
P1 = A.parents[1]; R = A.parents[3]
t = pd.read_csv(A / "results/cyp2d_exons.tsv", sep="\t")
ulc = pd.read_csv(P1 / "analyses/13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv", sep="\t")
ulc = ulc[(ulc.koref1_chrom == "chr22") & ulc.assigned_gene_name.fillna("").str.startswith("CYP2D")]
ann = {}
for h, hp in ((1, "paternal"), (2, "maternal")):
    for l in open(R / f"Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_Hap{h}.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3"):
        if "\tgene\t" not in l: continue
        f = l.split("\t"); m = re.search(r"gene_name=(CYP2D[^;\n]*)", f[8])
        if m and f[0] == "chr22": ann.setdefault(hp, []).append((m[1], int(f[3]), int(f[4])))
for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.primary_assembly.annotation.gff3.gz", "rt"):
    if "\tgene\t" in l and re.search(r"gene_name=CYP2D[678]", l):
        f = l.split("\t"); ann.setdefault("GRCh38", []).append((re.search(r"gene_name=([^;\n]+)", f[8])[1], int(f[3]), int(f[4])))
rows = []
for hp, g in t.groupby("haplotype"):
    g = g.sort_values("position"); cur = []
    for _, r in g.iterrows():
        if cur and r.position - cur[-1].position > 4000: rows.append((hp, cur)); cur = []
        cur.append(r)
    rows.append((hp, cur))
out = []
for hp, c in rows:
    s, e = c[0].position, c[-1].position + 300; d6 = sum(x.origin == "CYP2D6" for x in c); d7 = sum(x.origin == "CYP2D7" for x in c)
    ov = [(min(b, e) - max(a, s), n) for n, a, b in ann.get(hp, []) if a < e and b > s]
    nm = max(ov)[1] if ov else "no name"
    u = any((r.koref1_start < e + 3000) and (r.koref1_end > s - 3000) for _, r in ulc[ulc.hap == ("hap1" if hp == "paternal" else "hap2")].iterrows())
    out.append((hp, s, e, len(c), d6, d7, nm, "yes" if u else "no"))
for n, a, b in sorted(ann.get("GRCh38", []), key=lambda x: x[1]): out.append(("GRCh38", a, b, 0 if n.endswith("P") else 9, 9 if n == "CYP2D6" else 0, 9 if n == "CYP2D7" else 0, n, "no"))
o = pd.DataFrame(out, columns="assembly start end exons from_CYP2D6 from_CYP2D7 annotation_name initially_unknown_likely_coding".split())
o.to_csv(A / "results/cyp2d_copies.tsv", sep="\t", index=False); print(o.to_string())
