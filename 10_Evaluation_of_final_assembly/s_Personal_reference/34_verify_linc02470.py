"""Independent check of Figure 6E (LINC02470), without the phased variant file and the pipelines that gave the first result.
ATAC: read pairs of the promoter peak are assigned by their bowtie2 score on the paternal and on the maternal haplotype. 5mC: bisulfite reads (6 WGBS libraries on GRCh38) are assigned by heterozygous bases that bisulfite does not change.
RNA: raw reads of all blood RNA-seq libraries are assigned by 31-mers that occur once in one haplotype genome and never in the other. Output: results/linc02470_check.txt"""
import collections, glob, gzip, json, re, subprocess, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify/linc"; R = A.parents[3]; P4 = R / "20_Projects/P4_Haplotype_Multiomics"; BN = "/path/to/conda/envs/ribotin/bin/"; Z = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release/assembly"
GF = R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa"; FA = {1: Z / "KOREF1_HAP1.fa.gz", 2: Z / "KOREF1_HAP2.fa.gz"}; PEAK = {1: (9937264, 9938609), 2: (9926856, 9928201)}; G0 = {1: 9900000, 2: 9890000}; out = open(A / "results/linc02470_check.txt", "a" if len(sys.argv) > 1 else "w")
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
g = [l.rstrip("\n").split("\t") for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "rt") if "gene_name=LINC02470;" in l and l.startswith("chr12\t")]; gs, ge = next((int(x[3]) - 1, int(x[4])) for x in g if x[2] == "gene"); EX = sorted({(int(x[3]) - 1, int(x[4])) for x in g if x[2] == "exon"})
a0, a1 = gs - 20000, ge + 20000; q = W / "g.fa"; q.write_text(f">g\n{pysam.FastaFile(str(GF)).fetch('chr12', a0, a1).upper()}\n"); gseq = q.read_text().split("\n")[1]; M = {}; SQ = {}
for h in (1, 2):      # GRCh38 position -> haplotype position and base
    s = pysam.FastaFile(str(FA[h])).fetch("chr12", G0[h] - 60000, G0[h] + 160000).upper(); SQ[h] = (G0[h] - 60000, s); t = W / f"h{h}.fa"; t.write_text(f">h\n{s}\n"); M[h] = {}
    for l in subprocess.run([BN + "minimap2", "-cx", "asm5", "--secondary=no", str(t), str(q)], capture_output=True, text=True).stdout.splitlines():
        f = l.split("\t"); assert f[4] == "+"; x, y = int(f[2]), int(f[7])
        for n, o in re.findall(r"(\d+)([MIDNX=])", next(z for z in f if z.startswith("cg:Z:"))[5:]):
            n = int(n)
            if o in "M=X":
                for i in range(n): M[h].setdefault(x + i, y + i)
                x += n; y += n
            elif o == "I": x += n
            else: y += n
tss = next(int(x[4]) for x in g if x[2] == "gene")
def part_atac():
    for nm, pad in (("promoter window of the figure", 0), ("window + 1 kb on both sides", 1000)):
        D = []
        for b1 in sorted(glob.glob(str(P4 / "work/02_allelic_effects/atac/p1-atac-asca-koref-dualref-v1/dedup/hap1ref/*.bam"))):
            T = {}
            for h in (1, 2):
                r = collections.defaultdict(list); [r[x.query_name].append(x) for x in pysam.AlignmentFile(b1.replace("hap1ref", f"hap{h}ref")).fetch("chr12", PEAK[h][0] - pad, PEAK[h][1] + pad) if x.mapping_quality >= 30 and not x.flag & 0x904]; T[h] = {k: sum(x.get_tag("AS") for x in v) for k, v in r.items() if len(v) == 2}
            k = set(T[1]) & set(T[2]); one = len(set(T[1]) ^ set(T[2])); D.append((Path(b1).stem[-8:], sum(T[1][i] > T[2][i] for i in k), sum(T[1][i] < T[2][i] for i in k), sum(T[1][i] == T[2][i] for i in k), one))
        d = pd.DataFrame(D, columns="date paternal maternal no_difference one_reference_only".split()); say("\nATAC read pairs,", nm); say(d.to_string(index=False)); say("sum", d.iloc[:, 1:].sum().to_dict())
    s = pd.read_csv(P4 / "work/02_allelic_effects/atac/p1-atac-asca-koref-dualref-v1/statistics/atac_asca.tsv", sep="\t"); s = s[s.state != "insufficient"]; say("all tested peaks: paternal, maternal fragments", int(s.hap1_fragments.sum()), int(s.hap2_fragments.sum()))
def part_5mc():
    V = {}; CG = []
    for i in range(tss - 6000 - a0, tss + 6000 - a0):
        if i in M[1] and i in M[2]:
            x, y = (SQ[h][1][M[h][i]] for h in (1, 2))
            if x != y: V[a0 + i] = (x, y)
        if abs(a0 + i - tss) <= 670 and gseq[i:i + 2] == "CG" and all(i in M[h] and SQ[h][1][M[h][i]:M[h][i] + 2] == "CG" for h in (1, 2)): CG.append(a0 + i)
    say("\n5mC, bisulfite: CpG sites within 670 bp of the TSS", len(CG), "heterozygous bases within 6 kb", len(V)); cs = set(CG); N = np.zeros((6, 3, 2), int); n = np.zeros(6, int)
    for li, b in enumerate(sorted((R / "Results/KOREF_Methyl/Ref_GRCh38/MethylValueExtract.joined").glob("*WGBS*/*.multiple.deduplicated.bam"))):
        o = W / f"w{li}.bam"
        if not o.with_suffix(".bam.bai").exists(): (W / "r.bed").write_text(f"chr12\t{tss - 1500}\t{tss + 1500}\n"); subprocess.run(f"{BN}samtools view -@ 40 -u -L {W}/r.bed {b} | {BN}samtools sort -@ 8 -T {W}/t{li} -o {o} - && {BN}samtools index {o}", shell=True, check=True)
        P = collections.defaultdict(list); [P[r.query_name].append(r) for r in pysam.AlignmentFile(o).fetch("chr12") if r.mapping_quality >= 10]
        for rs in P.values():
            al = collections.Counter(); me = {}
            for r in rs:
                top = r.get_tag("XG") == "CT"; s, qv = r.query_sequence, r.query_qualities
                for y, x in r.get_aligned_pairs(matches_only=True):
                    if qv[y] < 20: continue
                    if x in V and set(V[x]) not in ({"C", "T"} if top else {"G", "A"},):
                        e = [({"C": "CT"}.get(v, v) if top else {"G": "GA"}.get(v, v)) for v in V[x]]; m = [s[y] in v for v in e]
                        if m[0] != m[1]: al[1 if m[0] else 2] += 1
                    if top and x in cs and s[y] in "CT": me[x] = s[y] == "C"
                    if not top and x - 1 in cs and s[y] in "GA": me[x - 1] = s[y] == "G"
            if not me: continue
            a = 0 if len(al) != 1 else next(iter(al)); N[li, a, 0] += sum(me.values()); N[li, a, 1] += len(me); n[li] += 1
    T = N.sum(0); say("calls by library (none/paternal/maternal: methylated, all)", N.tolist()); say("5mC all reads %.1f%% (%d calls), paternal %.1f%% (%d), maternal %.1f%% (%d)" % (100 * T[:, 0].sum() / T[:, 1].sum(), T[:, 1].sum(), 100 * T[1, 0] / max(1, T[1, 1]), T[1, 1], 100 * T[2, 0] / max(1, T[2, 1]), T[2, 1]))
RC = str.maketrans("ACGT", "TGCA"); can = lambda k: min(k, k[::-1].translate(RC)); K = 31
def kset(h):      # 31-mers of the exons of one haplotype -> exon position on GRCh38
    o = {}; inv = {v: k for k, v in M[h].items()}; s = SQ[h][1]
    for i, (a, b) in enumerate(EX):
        p = [M[h][x - a0] for x in range(a, b) if x - a0 in M[h]]; 
        for x in range(min(p), max(p) - K + 2): o.setdefault(can(s[x:x + K]), inv.get(x, -1) + a0)
    return o
def lib(a):
    n, f = a; C = collections.Counter(); hit = {}; o = [W / f"{n}.{i}.fq" for i in (1, 2)]
    subprocess.run([BN + "meryl-lookup", "-include", "-sequence", *map(str, f), "-mers", str(W / "spec.meryl"), "-threads", "12", "-output", *map(str, o)], check=True, capture_output=True); S1, S2 = json.loads((W / "spec.json").read_text())
    for x, y in zip(pysam.FastxFile(str(o[0])), pysam.FastxFile(str(o[1]))):
        c = {can(s[i:i + K]) for s in (x.sequence, y.sequence) for i in range(len(s) - K + 1)}; u, v = [S1[k] for k in c if k in S1], [S2[k] for k in c if k in S2]; e = "both" if u and v else "paternal" if u else "maternal" if v else "none"; C[e] += 1
    for x in o: x.unlink()
    return n, C
def part_rna():
    S = {h: kset(h) for h in (1, 2)}; k = [set(S[1]) - set(S[2]), set(S[2]) - set(S[1])]; (W / "c.fa").write_text("".join(f">{i}\n{x}\n" for i, x in enumerate(k[0] | k[1]))); m = BN + "meryl"; run = lambda *a: subprocess.run([m, *map(str, a)], check=True, capture_output=True, text=True).stdout
    run("count", f"k={K}", "threads=16", "memory=8", W / "c.fa", "output", W / "c.meryl"); cn = {}
    for h in (1, 2):
        run("count", f"k={K}", "threads=100", "memory=300", FA[h], "output", W / f"hap{h}.meryl"); cn[h] = {can(a): int(b) for a, b in (l.split() for l in run("print", "intersect", W / f"hap{h}.meryl", W / "c.meryl").splitlines() if l.strip())}
    ok = [{x: S[h][x] for x in k[h - 1] if cn[h].get(x, 0) == 1 and cn[3 - h].get(x, 0) == 0} for h in (1, 2)]; say("\nRNA: exons", len(EX), "haplotype-specific 31-mers, paternal and maternal", len(ok[0]), len(ok[1]), "of", len(k[0]), len(k[1])); (W / "spec.json").write_text(json.dumps(ok)); (W / "s.fa").write_text("".join(f">{i}\n{x}\n" for i, x in enumerate([*ok[0], *ok[1]]))); run("count", f"k={K}", "threads=16", "memory=8", W / "s.fa", "output", W / "spec.meryl")
    J = json.loads((P4 / "workflow/native_standard_quant/rna_libraries.json").read_text()); L = [(x["library_id"] + f"_{i}", (R / a, R / b)) for x in J if x["tissue"] == "blood" for i, (a, b) in enumerate(zip(x["r1"], x["r2"]))]; no = [n for n, f in L if not all(x.exists() for x in f)]; L = [x for x in L if x[0] not in no]; say(len(L), "blood libraries or lanes; listed but not on disk:", no)
    with Pool(24) as p: D = pd.DataFrame([{"library": n, **c} for n, c in p.imap_unordered(lib, L, chunksize=1)]).fillna(0).set_index("library").sort_index().astype(int)
    D.to_csv(A / "results/linc02470_rna_by_library.tsv", sep="\t"); say("read pairs", D.sum().to_dict(), "| libraries with >= 10 informative pairs", int(((D.paternal + D.maternal) >= 10).sum()), "more maternal in", int((((D.paternal + D.maternal) >= 10) & (D.maternal > D.paternal)).sum()))
for p in sys.argv[1:] or ("atac", "5mc", "rna"): globals()[f"part_{p}"]()
