"""Genes that are absent from, or duplicated on, a KOREF1 haplotype in contrast to GRCh38 and CHM13; alleles of CYP2D6; HiFi support of the UGT2B17 deletion and the CYP2D6 duplication."""
import re, subprocess, collections
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; pd.set_option("display.width", 260); MM = "/path/to/conda/envs/ribotin/bin/minimap2"
t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0); t = t[~t.chrom.isin(["chrX", "chrY"]) & ~t.index.str.contains("^OR[0-9]|^HLA|^KIR|^LILR|^IG|^TR[ABDG][VC]|ENSG")]; im = pd.read_csv(A / "results/isoseq_by_gene.tsv", sep="\t", index_col=0).n
c = ["chrom", "start", "cn_grch38", "cn_chm13", "cn_hap1", "cn_hap2", "id_chm13", "id_hap1", "id_hap2", "G_h1", "G_h2", "C_h1", "C_h2", "G_mq0"]
d = t[((t.G_h1 < .15) | (t.G_h2 < .15)) & (t.id_grch38 > 99)]; print("absent on a haplotype", len(d)); print(d[c].assign(iso=im.reindex(d.index)).sort_values(["chrom", "start"]).to_string())
d = t[((t.G_h1 > 1.7) | (t.G_h2 > 1.7)) & (t.G_mq0 < .5)]; print("extra on GRCh38", len(d)); print(d[c].assign(iso=im.reindex(d.index)).sort_values(["chrom", "start"]).to_string())
F = {"hap1": Z / "KOREF1_HAP1.fa.gz", "hap2": Z / "KOREF1_HAP2.fa.gz", "grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}; f = {k: pysam.FastaFile(str(v)) for k, v in F.items()}
gs = f["grch38"].fetch("chr22", 42126498, 42130810).upper(); q = W / "cyp.fa"; q.write_text(">CYP2D6\n" + gs + "\n"); CS = re.compile(r"([:*+\-])([0-9a-z]+)")
# positions from the A of the start codon (minus strand, NG_008376): ATG at GRCh38 42130792
K = {"100C>T (P34S, *10)": 42130692, "1847G>A (*4)": 42128945, "2851C>T (*2)": 42127941, "4181G>C (S486T)": 42126611}
for k in F:
    ln = {c: l for c, l in zip(f[k].references, f[k].lengths)}["chr22"]; a = max(0, int(re.match(r"\S+:(\d+)", t.loc["CYP2D6", "pos_" + k])[1]) - 120000); b = a + 260000; s = W / "reg.fa"; s.write_text(f">r\n{f[k].fetch('chr22', a, b).upper()}\n")
    for l in subprocess.run([MM, "-x", "asm20", "-c", "--cs", "-N", "20", "-p", "0.3", str(s), str(q)], capture_output=True, text=True).stdout.splitlines():
        x = l.split("\t")
        if int(x[10]) < 3000: continue
        base = {}; p = int(x[2]) if x[4] == "+" else int(x[3]); 
        for o, v in CS.findall(next(z for z in x if z.startswith("cs:Z:"))[5:]):
            if o == ":": p += int(v) if x[4] == "+" else -int(v)
            elif o == "*": base[p if x[4] == "+" else p - 1] = v; p += 1 if x[4] == "+" else -1
            elif o == "+": p += len(v) if x[4] == "+" else -len(v)
        ex9 = sum(1 for i in base if 42126498 + i < 42126760); print(k, f"chr22:{a + int(x[7])}-{a + int(x[8])} {x[4]} identity {100 * int(x[9]) / int(x[10]):.2f}% cov {int(x[3]) - int(x[2])}", {n: base.get(pp - 42126498 - 1, "ref") for n, pp in K.items()}, "exon 9 region differences", ex9)
BB = pysam.AlignmentFile(str(R / "20_Projects/P1_TTAGGA_Resource/analyses/06_NucFlag_Minimap2Secphase_HapChr46_Evaluation/corrected_bam/HiFi_minimap2_lrhqae_secphase/KOREF_FinalASM.Diploid.HiFi_1kb_QV20.minimap2_lrhqae.secphase_corrected.primary.bam"))
T = {k: pd.read_pickle(W / f"tiles.{k}.pkl") for k in ("grch38", "chm13")}; g = T["grch38"]; r = t.loc["UGT2B17"]; print("UGT2B17 GRCh38", r.start, r.end)
for h in ("h1", "h2"):
    x = g[(g.h == h) & (g.c == "chr4") & (g.tc == "chr4") & (g.ts > r.start - 130000) & (g.te < r.end + 130000)].sort_values("i"); print(h, [(int(a.i), int(a.ts), a.mq) for a in x.itertuples()][::4]); y = x.ts.to_numpy(); j = np.argmax(np.diff(y)); print("  largest jump", y[j], y[j + 1], "KOREF1", x.i.iloc[j], x.i.iloc[j + 1]); s = int(x.i.iloc[j]); n = [z for z in BB.fetch("chr4_Hap" + h[1], s, s + 10000) if not z.flag & 0x900 and z.reference_start < s + 1000 and z.reference_end > s + 9000]; print("  HiFi reads across 8 kb at the junction", len(n), "MAPQ", np.median([z.mapping_quality for z in n]) if n else "")
