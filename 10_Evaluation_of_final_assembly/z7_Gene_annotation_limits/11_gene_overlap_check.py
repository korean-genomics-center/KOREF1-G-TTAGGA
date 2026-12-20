#!/usr/bin/env python3
"""Independent check of what lies at the locus of each of the 1,552 genes initially labelled unknown likely coding.
1) repeats the status call of 13_NovelGenes/09 from freshly made PAF files and compares it with the stored table
2) lifts the coding exons (CDS) of every gene to T2T-CHM13 and GRCh38 through the alignment (cigar) and compares them, strand-aware, with the exons and CDS of the reference annotation:
   CDS (>= 50% of the lifted CDS bases overlap a CDS of a protein-coding gene on the same strand), exon (>= 50% overlap an exon on the same strand), part (any same-strand exon overlap below 50%),
   intron (inside a gene on the same strand, no exon overlap), antisense (only genes on the other strand), none (no gene)
usage: 11_gene_overlap_check.py <folder with r_chm13.paf r_grch38.paf s_chm13.paf s_grch38.paf>     Output: results/gene_overlap_check.tsv"""
import collections, re, sys
from pathlib import Path
import numpy as np, pandas as pd
A = Path(__file__).resolve().parent.parent; P1 = A.parents[1]; R = A.parents[3]; V = Path(sys.argv[1]); U = P1 / "analyses/13_NovelGenes/09_ulc_ortholog_annotation"
t = pd.read_csv(U / "03_final/ulc_ortholog_annotation.tsv", sep="\t"); t["qid"] = t.hap + "__" + t.gene_id; ids = set(t.gene_id)
PCG = {"protein_coding"} | {f"{a}_{b}_gene" for a in ("IG", "TR") for b in "CDJV"}
# coding exons of the 1,552 genes, relative to the region (0-based half-open); all transcripts of a gene joined
cds, exo, strand = collections.defaultdict(set), collections.defaultdict(set), {}; st0 = t.set_index("qid").koref1_start.to_dict()
for h in (1, 2):
    for l in open(R / f"Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_Hap{h}.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3"):
        if ("unknown_likely_coding" not in l and "StringTie" not in l) or ("\tCDS\t" not in l and "\texon\t" not in l): continue
        f = l.split("\t", 9); g = re.search(r"gene_id=([^;\n]+)", f[8]); q = f"hap{h}__{g[1]}" if g else None
        if q in st0: strand[q] = f[6]; (cds if f[2] == "CDS" else exo)[q].add((int(f[3]) - st0[q], int(f[4]) - st0[q] + 1))
nocds = {q for q in exo if q not in cds}; cds.update({q: exo[q] for q in nocds})      # genes annotated without a CDS: their exons
print("genes with CDS", len(cds) - len(nocds), "exons only", len(nocds), "of", len(t))
def merge(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
def ref_load(gff, btk):
    G = collections.defaultdict(list); X = collections.defaultdict(list); C = collections.defaultdict(list); bt = {}
    for l in open(gff):
        f = l.split("\t", 9)
        if len(f) < 9 or f[2] not in ("gene", "exon", "CDS"): continue
        a = f[8]; b = re.search(btk + r"=([^;\n]+)", a); b = b[1] if b else "."; n = re.search(r"gene_name=([^;\n]+)", a); n = n[1] if n else "."; r = (int(f[3]) - 1, int(f[4]), f[6], n, b)
        (G if f[2] == "gene" else X if f[2] == "exon" else C)[f[0]].append(r)
    out = []
    for D in (G, X, C):
        Z = {}
        for c, v in D.items(): v.sort(); Z[c] = (np.array([x[0] for x in v]), v, max(x[1] - x[0] for x in v))
        out.append(Z)
    return out
def hits(Z, c, a, b):
    if c not in Z: return []
    s, v, mx = Z[c]; i, j = np.searchsorted(s, a - mx), np.searchsorted(s, b); return [x for x in v[i:j] if x[1] > a and x[0] < b]
REF = {"chm13": ref_load(R / "Resources/ReferenceGenome/CHM13/Gene_Annotation/chm13.draft_v2.0.gene_annotation.gff3", "gene_biotype"), "grch38": ref_load(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.primary_assembly.annotation.gff3", "gene_type")}
def paf(p):
    D = collections.defaultdict(list)
    for l in open(p): f = l.rstrip("\n").split("\t"); D[f[0]].append((int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10]), next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)))
    return D
def place(v):                                                # best target chromosome, union coverage, identity: the rules of 03 and 06
    by = collections.Counter()
    for x in v: by[x[4]] += x[7]
    c = max(by, key=by.get); s = [x for x in v if x[4] == c]; return c, s, sum(b - a for a, b in merge([(x[1], x[2]) for x in s])) / v[0][0], sum(x[7] for x in s) / sum(x[8] for x in s)
def lift(s, exons):                                          # CDS intervals on the target (start, end, same orientation)
    o = []
    for ql, qs, qe, sd, c, ts, te, _, _, cg in s:
        if cg is None:                                       # second alignment, no cigar: linear interpolation in the block
            k = (te - ts) / (qe - qs)
            for a, b in exons:
                a, b = max(a, qs), min(b, qe)
                if a < b: o.append((ts + (a - qs) * k, ts + (b - qs) * k, 1) if sd == "+" else (ts + (qe - b) * k, ts + (qe - a) * k, 0))
            continue
        q, tp = (qs if sd == "+" else qe), ts
        for n, op in re.findall(r"(\d+)([MIDN=X])", cg):
            n = int(n)
            if op in "M=X":
                q0, q1 = (q, q + n) if sd == "+" else (q - n, q)
                for a, b in exons:
                    a, b = max(a, q0), min(b, q1)
                    if a < b: o.append((tp + a - q0, tp + b - q0, 1) if sd == "+" else (tp + q1 - b, tp + q1 - a, 0))
                q += n if sd == "+" else -n; tp += n
            elif op == "I": q += n if sd == "+" else -n
            else: tp += n
    return o
P = {k: (paf(V / f"r_{k}.paf"), paf(V / f"s_{k}.paf")) for k in REF}; first64 = set(t[t.transfer_status_asm20 == "koref1_specific_unmapped"].qid); rows = []
ORDER = ["CDS", "exon", "part", "intron", "antisense", "none", "not_lifted"]
for r in t.itertuples():
    q = r.qid; rec = {"qid": q, "query_part": "exon" if q in nocds else "CDS"}; gene = merge(cds[q]); gl = sum(b - a for a, b in gene); C1 = {}
    for k in REF:
        v = P[k][0].get(q); m = place(v) if v else None; C1[k] = m
        if q in first64: v2 = P[k][1].get(q); m = place(v2) if v2 else None
        ok = m and m[2] >= .5; rec[k + "_cov"], rec[k + "_id"] = (round(m[2], 3), round(m[3], 4)) if m else (0, 0)
        cl, nm, bt, fr = "not_lifted", ".", ".", 0
        if ok:
            c, s = m[0], m[1]; L = lift(s, gene); tot = sum(b - a for a, b, _ in L); G, X, Cc = REF[k]; score = {}
            for Z, key in ((Cc, "CDS"), (X, "exon")):
                cov = collections.defaultdict(list)
                for a, b, same in L:
                    want = strand[q] if same else {"+": "-", "-": "+"}[strand[q]]
                    for x in hits(Z, c, a, b):
                        if x[2] == want: cov[(x[3], x[4])].append((max(a, x[0]), min(b, x[1])))
                score[key] = {g_: sum(y - x for x, y in merge(z)) / gl for g_, z in cov.items() if key == "exon" or g_[1] in PCG}
            bc, be = (max(score[z].items(), key=lambda i: i[1]) if score[z] else ((".", "."), 0) for z in ("CDS", "exon"))
            if bc[1] >= .5: cl, (nm, bt), fr = "CDS", bc[0], bc[1]
            elif be[1] >= .5: cl, (nm, bt), fr = "exon", be[0], be[1]
            elif be[1] > 0: cl, (nm, bt), fr = "part", be[0], be[1]
            elif L:
                S = [x for a, b, same in L for x in hits(G, c, a, b) if x[2] == (strand[q] if same else {"+": "-", "-": "+"}[strand[q]])]; N = [x for a, b, _ in L for x in hits(G, c, a, b)]
                cl, nm, bt = ("intron", S[0][3], S[0][4]) if S else ("antisense", N[0][3], N[0][4]) if N else ("none", ".", ".")
        rec.update({k + "_class": cl, k + "_gene": nm, k + "_biotype": bt, k + "_fraction": round(fr, 3)})
    rec["first_mapped"] = any(m and m[2] >= .5 for m in C1.values()); rec["best_class"] = min((rec["chm13_class"], rec["grch38_class"]), key=ORDER.index); rows.append(rec)
o = pd.DataFrame(rows).merge(t[["qid", "gene_id", "hap", "koref1_chrom", "koref1_start", "region_len", "transfer_status", "transfer_status_asm20", "special_group", "homology_status", "curated_biotype", "assigned_gene_name", "chm13_qcov", "chm13_ident", "grch38_qcov", "grch38_ident"]], on="qid")
same = lambda a, b: (abs(a.astype(float) - b.astype(float)) < .0011); m1 = ~o.qid.isin(first64)
print("first alignment repeated: coverage equal", [int(same(o[m1][k + "_cov"], o[m1][k + "_qcov"]).sum()) for k in REF], "identity equal", [int(same(o[m1][k + "_id"], o[m1][k + "_ident"]).sum()) for k in REF], "of", int(m1.sum())); print("not mapped in the first alignment", int((~o.first_mapped).sum()), "stored", len(first64))
o.to_csv(A / "results/gene_overlap_check.tsv", sep="\t", index=False)
print(pd.crosstab(o.transfer_status, o.best_class)[[c for c in ORDER if c in set(o.best_class)]].to_string()); z = o[o.curated_biotype == "protein_coding"]; print(pd.crosstab(z.homology_status, z.best_class).to_string())
