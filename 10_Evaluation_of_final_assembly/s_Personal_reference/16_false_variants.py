"""Variants in coding exons of PMS2, KMT2C and SMN1 that HiFi reads show on GRCh38 and CHM13, against the variants KOREF1 really has (its own gene sequence aligned to the same reference).
A position is called when >=20% of the reads (and >=8 reads) carry the same substitution or an indel. Output: results/false_variants.tsv"""
import collections, gzip, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/medical"; R = A.parents[3]; MM = "/path/to/conda/envs/ribotin/bin/minimap2"
REF = {"grch38": R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "chm13": R / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}; Z = R / "20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly"
t = pd.read_csv(W / "gene_table.tsv", sep="\t", index_col=0); d = pd.read_csv(W / "hifi_reads.tsv", sep="\t", index_col=0); G = ("PMS2", "KMT2C", "SMN1"); cds = collections.defaultdict(set)
for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "rt"):
    x = l.split("\t")
    if len(x) > 8 and x[2] == "CDS" and "MANE_Select" in x[8] and (g := re.search("gene_name=([^;]+)", x[8])[1]) in G and re.fullmatch(r"chr\w{1,2}", x[0]): cds[g].add((x[0], int(x[3]) - 1, int(x[4]), int(re.search(r"exon_number=(\d+)", x[8])[1])))
F = {k: pysam.FastaFile(str(v)) for k, v in REF.items()}; K = {h: pysam.FastaFile(str(Z / f"KOREF1_HAP{h[1]}.fa.gz")) for h in ("h1", "h2")}; CS = re.compile(r"([:*+\-])([0-9a-z]+)")
def align(ref, q):      # returns {ref position: query base or 'del'/'ins'}
    a, b = W / "a.fa", W / "b.fa"; a.write_text(">a\n" + ref + "\n"); b.write_text(">b\n" + q + "\n"); o = subprocess.run([MM, "-x", "asm10", "-c", "--cs", str(a), str(b)], capture_output=True, text=True).stdout.splitlines(); V, C = {}, np.zeros(len(ref), bool)
    for l in sorted(o, key=lambda l: int(l.split("\t")[9])):
        f = l.split("\t"); p = int(f[7]); C[p:int(f[8])] = True
        for s, v in CS.findall(next(z for z in f if z.startswith("cs:Z:"))[5:]):
            if s == ":": p += int(v)
            elif s == "*": V[p] = v[1].upper(); p += 1
            elif s == "-": V[p] = "indel"; p += len(v)
            else: V[p - 1] = "indel"
    return V, C
rows = []
for k in REF:
    bam = pysam.AlignmentFile(str(W / f"hifi.{k}.bam"))
    for g in G:
        c, s, e = re.match(r"(\S+):(\d+)-(\d+)", t.loc[g, "pos_" + k]).groups(); s, e = int(s) - 2000, int(e) + 2000; ref = F[k].fetch(c, s, e).upper(); true = {}
        for h in ("h1", "h2"): cc, a, b = re.match(r"(\S+):(\d+)-(\d+)", t.loc[g, "pos_hap" + h[1]]).groups(); true[h], _ = align(ref, K[h].fetch(cc, int(a) - 2000, int(b) + 2000).upper())
        own = {r for r, x in d[d.gene == g].iterrows() if any(x.hap == h and x.chrom == (z := re.match(r"(\S+):(\d+)-(\d+)", t.loc[g, "pos_hap" + h[1]]))[1] and min(x.end, int(z[3])) - max(x.start, int(z[2])) > .5 * min(x.end - x.start, int(z[3]) - int(z[2])) for h in ("h1", "h2"))}
        gs = F["grch38"]
        for cc, a, b, ex in sorted(cds[g], key=lambda x: x[3]):
            q = gs.fetch(cc, a, b).upper(); i = ref.find(q); dd = 0
            if i < 0:   # exon differs on this reference: locate it through its flanks
                V, C = align(ref, gs.fetch(cc, a - 500, b + 500).upper()); w = np.flatnonzero(C); i = w[0] + 500 if len(w) else -1
                if i < 0: continue
            for x in bam.pileup(c, s + i - 2, s + i + (b - a) + 2, truncate=True, max_depth=5000, min_base_quality=0, min_mapping_quality=0, stepper="nofilter"):
                n, m, v = 0, 0, collections.Counter(); p = x.reference_pos - s; fo = collections.Counter()
                for r in x.pileups:
                    if r.alignment.flag & 0x900: continue
                    z = "indel" if (r.is_del or r.indel != 0) else r.alignment.query_sequence[r.query_position]; mine = r.alignment.query_name in own; n += 1; m += not mine; v[z] += 1; fo[z] += not mine
                for z, j in v.items():
                    if z != ref[p] and n and j / n >= .2 and j >= 8: T = sum(true[h].get(p) == z for h in true); rows.append((g, k, ex, f"{c}:{s + p + 1}", ref[p], z, n, m, j, fo[z], T, "true" if T else "false"))
                for z in {true[h].get(p) for h in true} - {None}:
                    if v[z] / max(n, 1) < .2 or v[z] < 8: rows.append((g, k, ex, f"{c}:{s + p + 1}", ref[p], z, n, m, v[z], fo[z], sum(true[h].get(p) == z for h in true), "missed"))
        ov = [r for r in bam.fetch(c, s + 2000, e - 2000) if not r.flag & 0x900]; print(g, k, "reads on the gene", len(ov), "from other KOREF1 loci", sum(r.query_name not in own for r in ov), "| own reads", len(own), "placed elsewhere", len(own - {r.query_name for r in ov}))
v = pd.DataFrame(rows, columns="gene ref exon pos ref_base alt depth foreign alt_reads alt_foreign true_haps status".split()); v.to_csv(A / "results/false_variants.tsv", sep="\t", index=False); print(v.groupby(["gene", "ref", "status"]).size().unstack(fill_value=0)); print(v.to_string())
