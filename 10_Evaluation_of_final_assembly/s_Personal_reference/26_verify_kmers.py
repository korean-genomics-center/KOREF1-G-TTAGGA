"""Independent check of the gene examples: Illumina k-mers (k = 21) of KOREF-S1 and both parents, which were not used to build these loci from long reads.
For every locus: copies that the reads ask for, against the copies in KOREF1, GRCh38 and CHM13. Output: results/verify_kmers.tsv"""
import gzip, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify"; R = A.parents[3]; Z = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; B = "/path/to/conda/envs/ribotin/bin/"; H = A.parent / "24_Hapmer_Regeneration/work/meryl"
FA = {"hap1": Z / "KOREF1_HAP1.fa.gz", "hap2": Z / "KOREF1_HAP2.fa.gz", "grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}
DB = {k: W / f"{k}.k21.meryl" for k in FA} | {"child": next(H.glob("child_illumina/*.k21.meryl")), "father": next(H.glob("parents/pat*.k21.meryl")), "mother": next(H.glob("parents/mat*.k21.meryl"))}
def sh(c): subprocess.run(c, shell=True, check=True, stderr=subprocess.DEVNULL)
def build(k):
    if not (DB[k] / "merylIndex").exists(): sh(f"{B}meryl count k=21 threads=40 memory=100 output {DB[k]} {FA[k]}")
t = pd.read_csv(A / "work/medical/gene_table.tsv", sep="\t", index_col=0); F = {k: pysam.FastaFile(str(v)) for k, v in FA.items()}; S = {}
for g in ["UGT2B17", "LCE3B", "LCE3C", "CYP2D6", "APOBEC3B", "LPA", "ARHGEF18", "SAR1B", "LCLAT1", "KMT2C"]:
    for k in FA:
        if t.loc[g, "cn_" + k] == 0: continue
        c, s, e = re.match(r"(\S+):(\d+)-(\d+)", t.loc[g, "pos_" + k]).groups(); s, e = int(s), int(e)
        if g == "CYP2D6" and k == "hap1": s, e = 42376264, 42394286
        S[g, k] = F[k].fetch(c, s, e).upper()
S["LCLAT1_Alu", "hap1"] = F["hap1"].fetch("chr2", 30505598, 30505935).upper()
S["control", "hap1"] = F["hap1"].fetch("chr7", 152357294, 152557294).upper()
q = W / "loci.fa"; q.write_text("".join(f">{g}|{k}\n{s}\n" for (g, k), s in S.items()))
def look(k): sh(f"{B}meryl-lookup -wig-count -sequence {q} -mers {DB[k]} -threads 16 -output {W}/{k}.wig")
with ThreadPoolExecutor(4) as P: list(P.map(build, FA)); list(P.map(lambda k: None if (W / f"{k}.wig").exists() else look(k), DB))
N = {}
for k in DB:
    for l in open(W / f"{k}.wig"):
        if l.startswith("variableStep"): n = l.split("chrom=")[1].split()[0]; a = N.setdefault((n, k), np.zeros(len(S[tuple(n.split("|"))]), int)); continue
        p, v = l.split(); a[int(p) - 1] = int(float(v))
C = str.maketrans("ACGT", "TGCA"); T = {}
for (g, k), s in S.items():
    V = {z: N.get((f"{g}|{k}", z), np.zeros(len(s), int)) for z in DB}
    for i in range(len(s) - 20):
        x = s[i:i + 21]
        if "N" in x: continue
        y = min(x, x[::-1].translate(C)); d = T.setdefault(g, {}).setdefault(y, dict.fromkeys(["L" + z for z in FA] + list(DB), 0)); d["L" + k] += 1
        for z in DB: d[z] = int(V[z][i])
T = {g: pd.DataFrame.from_dict(d, orient="index") for g, d in T.items()}; pd.to_pickle(T, W / "kmers.pkl")
c = T["control"]; c = c[(c.hap1 == 1) & (c.hap2 == 1)]; D = {k: c[k].median() / 2 for k in ("child", "father", "mother")}; print("haploid depth", D, "k-mers", len(c)); rows = []
for g, d in T.items():
    for k in ("KOREF1", "grch38", "chm13"):
        loc = d.Lhap1 + d.Lhap2 if k == "KOREF1" else d["L" + k]; tot = d.hap1 + d.hap2 if k == "KOREF1" else d[k]
        ok = (loc > 0) & (loc == tot) & ((d.Lhap1 + d.Lhap2 == d.hap1 + d.hap2)) & (d.grch38 == d.Lgrch38) & (d.chm13 == d.Lchm13); x = d[ok]; e = loc[ok] * (1 if k == "KOREF1" else 2)
        rows.append((g, k, len(x), int(e.sum()), *[round((x[z] / D[z]).sum()) for z in D], round((x.child / D["child"]).sum() / max(e.sum(), 1), 3), round(100 * (x.child <= 3).mean(), 2), x.child.median() / D["child"], x.father.median() / D["father"], x.mother.median() / D["mother"]))
o = pd.DataFrame(rows, columns="locus k-mers_of n expected reads_child reads_father reads_mother ratio pct_not_in_reads cn_child cn_father cn_mother".split()); o.to_csv(A / "results/verify_kmers.tsv", sep="\t", index=False, float_format="%.3f"); pd.set_option("display.width", 250); print(o.to_string())
