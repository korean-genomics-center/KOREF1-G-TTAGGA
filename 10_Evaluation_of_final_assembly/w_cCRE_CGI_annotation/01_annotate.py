#!/usr/bin/env python3
"""01_annotate.py - cCRE lift-over summary by class, and the genomic context of every CpG island (CGI), per haplotype.

cCREs : ENCODE SCREEN V4 registry (GRCh38) and its CrossMap lift to each haplotype (split and merged BEDs). For each class:
        elements in GRCh38; lifted as one block; lifted in fragments and merged; not lifted, split into elements on the
        sex chromosome absent from the haplotype (chrX for paternal, chrY for maternal) and the rest.
CGIs  : islands of the cgi_elements track (Takai-Jones calls on the soft-masked assembly). Each island is assigned to
        - promoter: overlaps +/-1 kb of the start of a protein-coding gene
        - gene body: overlaps a protein-coding gene, not its promoter
        - intergenic: the rest
        and, separately, to sequence with or without a GRCh38 alignment (query blocks of the GRCh38-to-KOREF1 chain).
        Islands in sequence without a GRCh38 alignment are classed rDNA > satellite (AlphaAnnotation) > SD (BISER, >90%) > other.
Outputs: results/ccre_by_class.tsv, results/cgi_context.tsv, results/cgi_summary.tsv, work/cgi_islands.hap{1,2}.tsv
"""
import csv, gzip, os, re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
P2 = os.environ.get("KOREF_RELEASES", "/path/to/KOREF/portal_release/releases")
L = Path(__file__).resolve().parents[1]
SCR = f"{R}/Resources/ReferenceGenome"
CHAIN = f"{R}/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/annotation/liftover/GRCh38_to_KOREF1_HAP{{h}}.over.chain.gz"
TRK = f"{P2}/korefome-p1-annotation-tracks-v3/tracks/KOREF1_HAP{{h}}"
GFF = f"{R}/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/annotation/genes/KOREF1_HAP{{h}}.genes.gff3.gz"      # Zenodo version 1.1
CLS = ["PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "CA", "TF"]
op = lambda f: gzip.open(f, "rt") if f.endswith(".gz") else open(f)

class Iv:
    """sorted, merged intervals per chromosome with overlap queries"""
    def __init__(s, items):
        d = defaultdict(list)
        for c, a, b in items: d[c].append((a, b))
        s.d = {}
        for c, v in d.items():
            v.sort(); m = []
            for a, b in v:
                if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
                else: m.append([a, b])
            s.d[c] = (np.array([x[0] for x in m]), np.array([x[1] for x in m]))
    def bp(s, c, a, b):
        if c not in s.d: return 0
        st, en = s.d[c]; i = np.searchsorted(en, a, "right"); j = np.searchsorted(st, b, "left")
        return int(sum(min(b, en[k]) - max(a, st[k]) for k in range(i, j)))

# ---- cCREs
src = {}; cls = {}
for l in open(f"{SCR}/GRCh38/SCREEN/GRCh38-cCREs.bed"):
    f = l.split("\t"); src[f[4]] = f[0]; cls[f[4]] = f[5].strip()
out = []
for h, absent in ((1, "chrX"), (2, "chrY")):
    frag = Counter(l.split("\t")[4] for l in open(f"{SCR}/KOREF1/SCREEN/GRCh38-cCREs.KOREF1_hap{h}.bed"))
    lifted = {l.split("\t")[4] for l in open(f"{SCR}/KOREF1/SCREEN/GRCh38-cCREs.KOREF1_hap{h}.merged.bed")}
    for c in CLS:
        ids = [i for i, k in cls.items() if k == c]; nl = [i for i in ids if i not in lifted]
        row = dict(haplotype=("paternal", "maternal")[h - 1], cls=c, grch38=len(ids), one_block=sum(frag[i] == 1 for i in ids if i in lifted),
                   merged=sum(frag[i] > 1 for i in ids if i in lifted), not_lifted_absent_sex_chr=sum(src[i] == absent for i in nl), not_lifted_other=sum(src[i] != absent for i in nl))
        assert row["one_block"] + row["merged"] + row["not_lifted_absent_sex_chr"] + row["not_lifted_other"] == row["grch38"]; out.append(row)
    print("hap", h, "lifted", len(lifted))
with open(L / "results/ccre_by_class.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)

# ---- CGIs
summ = []; ctx_rows = []
for h in (1, 2):
    hp = ("paternal", "maternal")[h - 1]; t = TRK.format(h=h)
    prom, body = [], []
    for l in op(GFF.format(h=h)):
        f = l.split("\t")
        if len(f) < 9 or f[2] != "gene" or not re.search(r"gene_(bio)?type=protein_coding(;|$)", f[8]): continue
        a, b = int(f[3]) - 1, int(f[4]); tss = a if f[6] == "+" else b
        prom.append((f[0], max(0, tss - 1000), tss + 1000)); body.append((f[0], a, b))
    PROM, BODY = Iv(prom), Iv(body)
    aln = []
    with gzip.open(CHAIN.format(h=h), "rt") as fi:
        for l in fi:
            if l.startswith("chain"):
                x = l.split(); q, qs, qst, pos = x[7], int(x[8]), x[9], int(x[10]); continue
            v = l.split()
            if not v: continue
            a = pos; b = pos + int(v[0]); aln.append((q, a, b) if qst == "+" else (q, qs - b, qs - a))
            if len(v) == 3: pos = b + int(v[2])
    ALN = Iv(aln)
    sat, rdna = [], []
    for l in op(f"{t}/centromeres/alpha_censat.bed.gz"):
        f = l.split("\t"); (rdna if f[3].startswith("rDNA") else sat).append((f[0], int(f[1]), int(f[2])))
    SAT, RDNA = Iv(sat), Iv(rdna)
    SD = Iv((f[0], int(f[1]), int(f[2])) for f in (l.split("\t") for l in op(f"{t}/segmental_duplications/biser_strict.coverage.bed.gz")))
    isl = []; n_el = Counter()
    for l in op(f"{t}/cpg/cgi_elements.bed.gz"):
        f = l.rstrip("\n").split("\t"); n_el[f[3]] += 1
        if f[3] != "CGI": continue
        c, a, b = f[0], int(f[1]), int(f[2]); n = b - a
        loc = "promoter" if PROM.bp(c, a, b) else "gene body" if BODY.bp(c, a, b) else "intergenic"
        g = ALN.bp(c, a, b) / n; new = g < 0.5
        reg = ("rDNA" if RDNA.bp(c, a, b) >= n / 2 else "satellite" if SAT.bp(c, a, b) >= n / 2 else "SD" if SD.bp(c, a, b) >= n / 2 else "other") if new else ""
        isl.append(dict(chrom=c, start=a, end=b, length=n, gc_pct=f[13], obs_exp=f[14], location=loc, grch38_aligned_frac=f"{g:.3f}", no_grch38=int(new), region_without_grch38=reg))
    with open(L / f"work/cgi_islands.hap{h}.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(isl[0]), delimiter="\t"); w.writeheader(); w.writerows(isl)
    L_ = np.array([x["length"] for x in isl])
    summ.append(dict(haplotype=hp, islands=len(isl), mb=f"{L_.sum() / 1e6:.2f}", median_length=int(np.median(L_)), mean_gc=f"{np.mean([float(x['gc_pct']) for x in isl]):.1f}",
                     mean_obs_exp=f"{np.mean([float(x['obs_exp']) for x in isl]):.2f}", shores=n_el["Shore"], shelves=n_el["Shelf"], open_sea=n_el["Open_Sea"],
                     promoter=sum(x["location"] == "promoter" for x in isl), gene_body=sum(x["location"] == "gene body" for x in isl), intergenic=sum(x["location"] == "intergenic" for x in isl),
                     protein_coding_genes=len(prom), promoters_with_cgi=sum(PROM_HIT for PROM_HIT in [0]),
                     no_grch38=sum(x["no_grch38"] for x in isl), **{f"no_grch38_{k}": sum(x["region_without_grch38"] == k for x in isl) for k in ("rDNA", "satellite", "SD", "other")}))
    # protein-coding promoters that hold a CGI
    CG = Iv((x["chrom"], x["start"], x["end"]) for x in isl); summ[-1]["promoters_with_cgi"] = sum(CG.bp(c, a, b) > 0 for c, a, b in prom)
    print(summ[-1])
with open(L / "results/cgi_summary.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(summ[0]), delimiter="\t"); w.writeheader(); w.writerows(summ)
