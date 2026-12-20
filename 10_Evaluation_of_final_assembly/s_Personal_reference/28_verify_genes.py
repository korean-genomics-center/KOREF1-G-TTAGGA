"""CYP2D6 proteins of every copy, overlap of the example loci with the known-issues track, haplotype support of LINC02470 in raw reads. Output: printed"""
import gzip, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify"; R = A.parents[3]; Z = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release"; MM = "/path/to/conda/envs/ribotin/bin/minimap2"
FA = {"hap1": Z / "assembly/KOREF1_HAP1.fa.gz", "hap2": Z / "assembly/KOREF1_HAP2.fa.gz", "grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}; F = {k: pysam.FastaFile(str(v)) for k, v in FA.items()}
gff = R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz"; ex = []
for l in gzip.open(gff, "rt"):
    if l.startswith("chr22\t") and "gene_name=CYP2D6;" in l and "MANE_Select" in l and "\tCDS\t" in l: x = l.split("\t"); ex.append((int(x[3]) - 1, int(x[4])))
ex = sorted(set(ex)); C = str.maketrans("ACGT", "TGCA"); rc = lambda s: s[::-1].translate(C); g0 = 42126400; gs = F["grch38"].fetch("chr22", g0, 42131000).upper()
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")); tr = lambda s: "".join(AA.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3)); cds = lambda m: "".join(rc("".join(m.get(i - g0, "") for i in range(s, e))) for s, e in reversed(ex))
ref = tr(cds(dict(enumerate(gs)))); print("CYP2D6 exons", len(ex), "protein", len(ref), ref[:8], ref[-5:]); q = W / "cyp_ref.fa"; q.write_text(">r\n" + gs + "\n")
for k, c, s, e in (("hap1", "chr22", 42376000, 42380800), ("hap1", "chr22", 42389700, 42394500), ("hap2", "chr22", 40585500, 40590400), ("chm13", "chr22", 42605700, 42610600)):
    t = W / "cyp_q.fa"; sq = F[k].fetch(c, s, e).upper(); t.write_text(">q\n" + sq + "\n"); l = max(subprocess.run([MM, "-x", "asm20", "-c", "--cs", str(q), str(t)], capture_output=True, text=True).stdout.splitlines(), key=lambda l: int(l.split("\t")[10])).split("\t"); m = {}; p = int(l[7]); sn, ind = [], []
    for o, v in re.findall(r"([:*+\-])([0-9a-z]+)", next(z for z in l if z.startswith("cs:Z:"))[5:]):
        if o == ":":
            for i in range(int(v)): m[p + i] = gs[p + i]
            p += int(v)
        elif o == "*": m[p] = v[1].upper(); sn.append((g0 + p, v)); p += 1
        elif o == "+": m[p - 1] += v.upper(); ind.append((g0 + p, "+" + v[:12]))
        else: ind.append((g0 + p, "-" + v[:12])); p += len(v)
    pr = tr(cds(m)); dif = [f"{a}{i + 1}{b}" for i, (a, b) in enumerate(zip(ref, pr)) if a != b] if len(pr) == len(ref) else f"length {len(pr)} vs {len(ref)}"; sp = [x for x, _ in sn if any(x in (s - 1, s - 2, e, e + 1) for s, e in ex)]; print(k, s, e, "2988G>A (*41)", m.get(42127802 - g0, "?"), gs[42127802 - g0], l[4], "aligned", l[7], l[8], "SNV", len(sn), "indel", ind, "| protein", dif, "| splice", sp)
t = pd.read_csv(A / "work/medical/gene_table.tsv", sep="\t", index_col=0)
for f in sorted((Z / "quality_control/known_issues").rglob("*.bed.gz")):
    d = pd.read_csv(f, sep="\t", comment="#", header=None, usecols=[0, 1, 2], names=list("cse"), low_memory=False); d = d[pd.to_numeric(d.s, errors="coerce").notna()].astype({"s": int, "e": int}); h = 1 if re.search("hap1|pat", f.name, re.I) else 2 if re.search("hap2|mat", f.name, re.I) else 0; print(f.name, len(d), d.c.iloc[0])
    for g in ["UGT2B17", "LCE3B", "CYP2D6", "APOBEC3A", "LPA", "ARHGEF18", "SAR1B", "LCLAT1", "KMT2C"]:
        for hh in (1, 2):
            if h and h != hh or g not in t.index: continue
            m = re.match(r"(\S+):(\d+)-(\d+)", str(t.loc[g, f"pos_hap{hh}"])); x = d[(d.c.str.contains(rf"^{m[1]}(?:_|$)")) & (d.s < int(m[3]) + 20000) & (d.e > int(m[2]) - 20000)]
            if len(x): print("   ", g, hh, x.values.tolist()[:5])
