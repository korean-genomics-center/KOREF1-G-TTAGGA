#!/usr/bin/env python3
"""
07_stratify_loci.py — locus-level tables of the comparison with KOREF-S1 v2.1.
 (i)  all 997 regions of KOREF1-G-TTAGGA without alignment to KOREF-S1 v2.1 (SyRI NOTAL), with class and genes
 (ii) N-gaps (>=100 bp) of KOREF-S1 v2.1 placed on KOREF1-G-TTAGGA by 06_lift_ngaps.py, with class of the sequence
      that now fills them, and their overlap with (i)
Region classes: same priority partition as 01_notal_stratify.py (asserted below against its output table).
"""
import ast, re
from collections import defaultdict
import pandas as pd, pysam

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
T = f"{A}/results/tables"
# take the definitions (not the top-level run) of 01_notal_stratify.py so that both scripts share one implementation
src = open(f"{A}/scripts/01_notal_stratify.py").read()
tree = ast.parse(src)
tree.body = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.Assign, ast.FunctionDef))]
ns = {}
exec(compile(tree, "01_notal_stratify", "exec"), ns)
merge, subtract, intersect, bp = (ns[k] for k in ("merge", "subtract", "intersect", "bp"))
CLASSES, HAPS, ACRO = ns["CLASSES"], ns["HAPS"], ns["ACRO"]


def partition(hap):
    cfg = ns["ann"](hap)
    fai = ns["read_fai"](cfg["fai"])
    rdna, cs, sub, act = ns["read_censat"](cfg["censat"], True)
    sd = ns["read_bed3"](cfg["sd"])
    out = {}
    for c in HAPS[hap]["chroms"]:
        L, used, d = fai[c], [], {}
        for k, iv in (("rDNA", rdna.get(c, [])), ("CenSat", cs.get(c, [])),
                      ("AcroPArm", [[0, act[c]]] if c in ACRO and c in act else []), ("SD", sd.get(c, [])),
                      ("TeloSubtelo", [[0, min(500_000, L)], [max(0, L - 500_000), L]]), ("Other", [[0, L]])):
            d[k] = subtract(merge([list(x) for x in iv]), used)
            used = merge([list(x) for x in used + d[k]])
        out[c] = d
    return out, sub, fai


def genes(hap):
    import glob
    f = glob.glob(f"{ROOT}/Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_{hap.capitalize()}.*gff3")[0]
    g = defaultdict(list)
    for l in open(f):
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene" or not re.search(r"gene_(bio)?type=protein_coding", p[8]):
            continue
        m = re.search(r"source_gene_common_name=([^;]+)", p[8]) or re.search(r"gene_name=([^;]+)", p[8])
        g[p[0]].append((int(p[3]) - 1, int(p[4]), m.group(1)))
    return g


def syn_range(hap, c):
    """outermost SyRI syntenic (SYNAL) coordinates on KOREF1: the part of the chromosome the previous scaffold reached"""
    v = [(int(p[1]), int(p[2])) for p in (l.rstrip("\n").split("\t") for l in
         open(f"{ns['SYRI']}/{hap}/syri/{c}/koref1_vs_korefsv1_{hap}_{c}_syri.out")) if p[10] == "SYNAL"]
    return min(a for a, _ in v), max(b for _, b in v)


def comp(iv, part):
    return {k: bp(intersect(iv, part[k])) for k in CLASSES}


lift = pd.read_csv(f"{T}/ngaps_lifted.tsv", sep="\t")
ref = pd.read_csv(f"{T}/notal_by_region_class.tsv", sep="\t")
R, N, S = [], [], []
for hap, meta in HAPS.items():
    part, sub, fai = partition(hap)
    G = genes(hap)
    nt = defaultdict(list)
    for l in open(f"{A}/results/beds/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.merged.bed"):
        c, s, e = l.split()[:3]
        nt[c].append([int(s), int(e)])
    d = lift[(lift.hap == hap) & (lift.status != "short")]
    pl = d[d.r_start.notna()]
    tot, fillbp, fill_all = defaultdict(int), defaultdict(int), 0
    ov = EX = 0
    for c in meta["chroms"]:
        P = part[c]
        gp = pl[pl.chrom == c]
        giv = [(int(a), int(b), st) for a, b, st in zip(gp.r_start, gp.r_end, gp.status)]
        fl = merge([[a, b] for a, b, st in giv if b > a and st != "overlap"])
        fill_all += bp(fl)
        EX += bp(merge([[a, b] for a, b, st in giv if b > a and st in ("within", "between")]))
        ov += bp(intersect(fl, nt[c]))
        for k, v in comp(fl, P).items():
            fillbp[k] += v
        lo, hi = syn_range(hap, c)
        for s, e in nt[c]:
            m = comp([[s, e]], P)
            hit = [st for a, b, st in giv if a <= e and b >= s and st != "overlap"]
            ctx = ("N-gap, exact" if any(x != "bracketed" for x in hit) else "N-gap, approximate" if hit
                   else "beyond previous scaffold end" if e <= lo + 1000 or s >= hi - 1000 else "no N-gap")
            for k, v in m.items():
                tot[k] += v
            gs = [n for a, b, n in G[c] if intersect([[s, e]], [[a, b]]) and bp(intersect([[s, e]], [[a, b]])) >= 0.5 * (b - a)]
            R.append(dict(haplotype=meta["label"], chrom=c, start=s, end=e, length_bp=e - s, main_class=max(m, key=m.get),
                          **{f"{k}_bp": v for k, v in m.items()},
                          context=ctx, n_prev_Ngaps=len(hit),
                          n_protein_coding=len(gs), protein_coding=",".join(sorted(set(gs)))))
        for r in gp.itertuples():
            a, b = int(r.r_start), int(r.r_end)
            m = comp([[a, max(b, a + 1)]], P)
            N.append(dict(haplotype=meta["label"], chrom=c, start=a, end=b, placement=r.status, N_bp_prev=r.N_bp,
                          filled_bp=0 if r.status == "overlap" else b - a, main_class=max(m, key=m.get),
                          in_unaligned=any(x[0] <= b and x[1] >= a for x in nt[c])))
    for k in CLASSES:
        assert tot[k] == int(ref[(ref.hap == hap) & (ref.region_class == k)].NOTAL_bp.iloc[0]), (hap, k)
    ntb = sum(tot.values())
    S.append(dict(haplotype=meta["label"], Ngaps_ge100=len(d), placed=len(pl), terminal=int((d.status == "terminal").sum()),
                  exact=int(pl.status.isin(["within", "between", "overlap"]).sum()), bracketed=int((pl.status == "bracketed").sum()),
                  exact_fill_union_bp=EX, prev_N_bp=int(pl.N_bp.sum()), filled_union_bp=fill_all, unaligned_bp=ntb, unaligned_in_filled_bp=ov,
                  pct_unaligned_in_filled=round(100 * ov / ntb, 1), **{f"fill_{k}": fillbp[k] for k in CLASSES}))
R, N, S = map(pd.DataFrame, (R, N, S))
assert len(R) == 997
R.to_csv(f"{T}/SuppTable_unaligned_regions_997.tsv", sep="\t", index=False)
N.to_csv(f"{T}/SuppTable_prev_Ngaps_filled.tsv", sep="\t", index=False)
S.to_csv(f"{T}/loci_summary.tsv", sep="\t", index=False)
print(S.T.to_string())
print(R.groupby(["haplotype", "main_class"]).agg(n=("length_bp", "size"), Mb=("length_bp", lambda x: x.sum() / 1e6)).to_string())
print(N.groupby(["haplotype", "main_class"]).agg(n=("start", "size"), med_fill=("filled_bp", "median"), inNT=("in_unaligned", "mean")).to_string())
E = N[N.placement.isin(["within", "between"])]
print("exact placements, fill:", E.groupby("haplotype").filled_bp.describe().to_string())
print("regions touching an N-gap", R.groupby("haplotype").n_prev_Ngaps.agg([("any", lambda x: (x > 0).sum()), "size"]).to_string())
print(R.groupby(["haplotype", "context"]).length_bp.agg(["size", "sum"]).to_string())
print(R.groupby("context").length_bp.agg(["size", "sum"]).to_string())
for h, g in R.groupby("haplotype"):
    print(h, "regions with >=1 protein-coding gene", (g.n_protein_coding > 0).sum())
print("genes", R.groupby("haplotype").n_protein_coding.sum().to_string())
print(R.sort_values("length_bp", ascending=False).head(20)[["haplotype", "chrom", "start", "end", "length_bp", "main_class", "n_prev_Ngaps", "n_protein_coding"]].to_string())
print(R[R.main_class.isin(["SD", "Other"])].sort_values("length_bp", ascending=False).head(25)[["haplotype", "chrom", "start", "end", "length_bp", "main_class", "n_prev_Ngaps", "protein_coding"]].to_string())

# sequence check of the lift: anchors must be identical in both assemblies
F = {h: pysam.FastaFile(ns["ann"](h)["fai"][:-4]) for h in HAPS}
S11 = ns["SYRI"]
ok = n = 0
for (h, c), g in lift[lift.r_start.notna() & lift.status.isin(["within", "between"]) & (lift.r_end > lift.r_start)].groupby(["hap", "chrom"]):
    if c not in ("chr1", "chr7", "chr17", "chrY", "chrX", "chr22"):
        continue
    q = f"{S11}/{h}/alignment/{c}/{c}.rc.fa" if g.q_rc.iloc[0] else f"{S11}/../koref_s1_perchr/{'pat' if h=='hap1' else 'mat'}/{c}.fa"
    s = "".join(l.strip() for l in open(q) if l[0] != ">").upper()
    comp_ = str.maketrans("ACGT", "TGCA")
    for r in g.itertuples():
        a = s[int(r.q_start - r.left_dist) - 100:int(r.q_start - r.left_dist)]
        b = s[int(r.q_end + r.right_dist):int(r.q_end + r.right_dist) + 100]
        x = F[h].fetch(c, int(r.r_start) - 100, int(r.r_start)).upper(); y = F[h].fetch(c, int(r.r_end), int(r.r_end) + 100).upper()
        rc = lambda t: t.translate(comp_)[::-1]
        ok += (a == x and b == y) or (rc(b) == x and rc(a) == y)
        n += 1
print(f"anchor sequence identity check: {ok}/{n}")
