#!/usr/bin/env python3
"""Tracks of Figure 21 C, F and G.
1) work/tracks21/blocks.tsv: minimap2 (-x asm20) blocks of GRCh38 against each KOREF1 haplotype at the CYP2D and HLA-DR loci; an alignment is split at every insertion or deletion >= 500 bp
2) work/tracks21/cyp2d_ont_reads.tsv: ONT primary alignments (MAPQ >= 20) to the paternal CYP2D locus that span chr22:42,374,000-42,396,500 (both CYP2D6-like copies)
3) results/prkrap1_copies.tsv: PRKRAP1 in every haplotype that carries it, aligned to the PRKRA coding sequence (GENCODE v49): start codon, 2-bp deletion, first stop codon, open reading frame
Inputs: results of 05 (work/unaligned/*.paf, mhc.hap*.fa), 09 (work/cyp2d)."""
import os, re, subprocess, gzip
from pathlib import Path
A = Path(__file__).resolve().parent.parent; R = A.parents[3]; O = A / "work/tracks21"; O.mkdir(parents=True, exist_ok=True)
B = "/path/to/conda/envs/ribotin/bin/"; MM, SAM = B + "minimap2", B + "samtools"
G = R / "Resources/ReferenceGenome"; GR = G / "GRCh38/GENCODE_v49/GRCh38.p14.genome.fa"; KO = str(R / "Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap%d.Reordered.fasta")
def region(fa, seq, s, e):                                   # 1-based inclusive
    if Path(str(fa) + ".fai").exists(): return "".join(subprocess.run([SAM, "faidx", str(fa), f"{seq}:{s}-{e}"], capture_output=True, text=True, check=True).stdout.splitlines()[1:]).upper()
    out, pos, on = [], 0, False                              # no index: read the sequence line by line, the reference folder stays untouched
    for l in open(fa):
        if l[0] == ">":
            if on: break
            on = l[1:].split()[0] == seq; continue
        if on:
            l = l.strip(); a, b = pos + 1, pos + len(l); pos = b
            if b >= s and a <= e: out.append(l[max(0, s - a):e - a + 1])
            if a > e: break
    return "".join(out).upper()
# ---- 1 blocks
LOCI = {"CYP2D": ("chr22", 42_122_000, 42_160_000, {1: (42_372_000, 42_420_000), 2: (40_582_000, 40_620_000)}), "HLA-DR": ("chr6", 32_430_000, 32_660_000, {1: (32_390_000, 32_700_000), 2: (32_430_000, 32_660_000)})}
rows = []
for L, (c, s, e, hp) in LOCI.items():
    (O / "t.fa").write_text(f">g\n{region(GR, c, s, e)}\n")
    for h, (a, b) in hp.items():
        (O / "q.fa").write_text(f">k\n{region(KO % h, c, a, b)}\n")
        for l in subprocess.run([MM, "-cx", "asm20", "--eqx", "--secondary=no", str(O / "t.fa"), str(O / "q.fa")], capture_output=True, text=True, check=True).stdout.splitlines():
            f = l.split("\t"); cg = next(x[5:] for x in f if x.startswith("cg:Z:")); qs, qe, ts = int(f[2]), int(f[3]), int(f[7]); rev = f[4] == "-"; q = t = q0 = t0 = eq = mm = 0; out = []
            for n, op in re.findall(r"(\d+)([MIDNX=])", cg):
                n = int(n)
                if op in "ID" and n >= 500: out.append((q0, q, t0, t, eq, mm)); q += n * (op == "I"); t += n * (op == "D"); q0, t0, eq, mm = q, t, 0, 0
                else: q += n * (op != "D"); t += n * (op != "I"); eq += n * (op == "="); mm += n * (op == "X")
            out.append((q0, q, t0, t, eq, mm))
            for x0, x1, y0, y1, eq, mm in out:
                if x1 - x0 < 300: continue
                k0, k1 = (a + qe - x1, a + qe - x0) if rev else (a + qs + x0, a + qs + x1)
                rows.append((L, {1: "paternal", 2: "maternal"}[h], c, s + ts + y0, s + ts + y1, k0, k1, f[4], f[11], f"{eq / (eq + mm):.4f}"))
(O / "blocks.tsv").write_text("locus\thaplotype\tchrom\tgrch38_start\tgrch38_end\tkoref1_start\tkoref1_end\tstrand\tmapq\tblock_identity_without_gaps\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
for r in rows: print(*r)
# ---- 2 spanning ONT reads
bam = subprocess.run(["bash", "-c", f"source {A}/../21_rDNA_CopyNumber/config/env.sh && echo $ONT_BAM"], capture_output=True, text=True, check=True).stdout.strip(); rd = []
for l in subprocess.run([SAM, "view", "-F", "0x904", "-q", "20", bam, "chr22_Hap1:42374000-42396500"], capture_output=True, text=True, check=True).stdout.splitlines():
    f = l.split("\t"); s = int(f[3]); e = s + sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]) if op in "MDN=X")
    rd.append((s, e, int(f[4]), int(s <= 42_374_000 and e >= 42_396_500)))
rd.sort(); (O / "cyp2d_ont_reads.tsv").write_text("start\tend\tmapq\tspans_both\n" + "".join("\t".join(map(str, r)) + "\n" for r in rd)); print("ONT reads", len(rd), "spanning", sum(r[3] for r in rd))
# ---- 3 PRKRAP1 copies
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; T = {x + y + z: aa[16 * i + 4 * j + k] for i, x in enumerate("TCAG") for j, y in enumerate("TCAG") for k, z in enumerate("TCAG")}
tr = lambda s: "".join(T.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
ann = next((G / "GRCh38/GENCODE_v49").glob("gencode.v49.primary_assembly.annotation.gff3")); cds = []
for l in subprocess.run(["grep", "gene_name=PRKRA;", str(ann)], capture_output=True, text=True).stdout.splitlines():
    if "\tCDS\t" in l and "Ensembl_canonical" in l: f = l.split("\t"); cds.append((int(f[3]), int(f[4]), f[0], f[6]))
cds = sorted(set(cds), reverse=cds[0][3] == "-"); comp = str.maketrans("ACGTN", "TGCAN"); ref = "".join((lambda s: s[::-1].translate(comp) if st == "-" else s)(region(GR, c, a, b)) for a, b, c, st in cds)
print("PRKRA CDS", len(ref), "bp", len(tr(ref).rstrip('*')), "aa"); out = [("PRKRA", "GRCh38", cds[0][2], min(x[0] for x in cds), ref)]
ASM = [("KOREF1 paternal", "KOREF1_pat", KO % 1), ("CN1 maternal", "CN1_mat", G / "CN1/CN1_mat.v1.0.1.fasta"), ("HG002 paternal", "HG002_pat", G / "HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna"), ("I002C paternal", "I002C_pat", G / "I002C/I002C_Paternal_v0.7.fasta"),
       ("GRCh38 GL000253.2", "GRCh38_p14", GR), ("GRCh38 GL000256.2", "GRCh38_p14", GR)]
for nm, k, fa in ASM:
    for l in open(A / f"work/unaligned/models.{k}.paf"):
        f = l.split("\t")
        if "G0061361" not in f[0] or int(f[10]) < 900 or (nm.startswith("GRCh38") and f[5] != nm.split()[1]): continue
        assert f[4] == "+"; s0 = int(f[7]) - int(f[2]); out.append((nm, k, f[5], s0 + 1, region(fa, f[5], s0 + 1, s0 + 942)))
res = []
for nm, k, c, s, q in out:
    (O / "a.fa").write_text(f">r\n{ref}\n"); (O / "b.fa").write_text(f">q\n{q}\n")
    d = next(iter(subprocess.run([MM, "-cx", "asm20", "--eqx", str(O / "a.fa"), str(O / "b.fa")], capture_output=True, text=True).stdout.splitlines()), "").split("\t")
    p = tr(q); res.append((nm, c, s, q[:105], q[:3], p.find("*") + 1, p.find("*") if q[:3] == "ATG" else 0, len(ref), f"{int(d[9]) / int(d[10]):.4f}" if len(d) > 10 else ".", next((x[5:] for x in d if x.startswith("cg:Z:")), ".").strip()))
(A / "results/prkrap1_copies.tsv").write_text("copy\tsequence\tstart\tfirst_105_bases\tfirst_codon\tfirst_stop_codon\torf_aa_from_first_codon\tprkra_cds_bp\tidentity_to_prkra_cds\tcigar\n" + "".join("\t".join(map(str, r)) + "\n" for r in res))
for r in res: print(*r[:3], r[3][:40], *r[4:])
