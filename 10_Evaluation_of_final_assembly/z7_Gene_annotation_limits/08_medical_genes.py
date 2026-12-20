#!/usr/bin/env python3
"""Medically relevant genes among the genes initially labelled unknown likely coding (Figure 21D).
A gene counts when a ULC gene covers at least 90% of the Ensembl canonical transcript of the GENCODE v49 gene (GRCh38 overlap / transcript span) at >= 98% identity and the gene is on the
medically relevant gene list used for Table 10 (analyses/40_KnownIssues_Landscape/ref/GRCh38_mrg_full_gene.bed). For each such gene and haplotype:
copies named with the gene in the final KOREF1 annotation (CAT + CHM13 and GRCh38 Liftoff) and copies initially labelled unknown likely coding.
kind: gene not named (the haplotype has no copy named with the gene), extra copy (the ULC gene lies apart from the named copies), model at the named gene (overlaps a named copy)
Output: results/medical_genes_ulc.tsv"""
import collections, gzip, re
from pathlib import Path
import pandas as pd
A = Path(__file__).resolve().parent.parent; P1 = A.parents[1]; R = A.parents[3]
t = pd.read_csv(P1 / "analyses/13_NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv", sep="\t")
mrg = {l.split("\t")[3].strip() for l in open(P1 / "analyses/40_KnownIssues_Landscape/ref/GRCh38_mrg_full_gene.bed") if not l.startswith("#")}
glen = {}
for l in gzip.open(R / "Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.primary_assembly.annotation.gff3.gz", "rt"):
    if "\ttranscript\t" in l and "Ensembl_canonical" in l:
        f = l.split("\t"); m = re.search(r"gene_name=([^;]+)", f[8])
        if m: glen[m[1]] = int(f[4]) - int(f[3]) + 1
t["frac"] = t.grch38_overlap_bp / t.assigned_gene_name.map(glen)
x = t[t.assigned_gene_name.isin(mrg) & (t.frac >= .9) & (t.grch38_ident >= .98)]
named = {}; iv = collections.defaultdict(list)
for h in (1, 2):
    c = collections.Counter()
    for l in open(R / f"Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_Hap{h}.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3"):
        if "\tgene\t" not in l: continue
        m = re.search(r"(?:gene_name|Name)=([^;\n]+)", l.split("\t")[8])
        if m and m[1] in set(x.assigned_gene_name): f = l.split("\t"); c[m[1]] += 1; iv[(h, m[1])].append((f[0], int(f[3]), int(f[4])))
    named[h] = c
rows = []
def kind(g, s, h):
    u = s[s.hap == f"hap{h}"]
    if not len(u): return "."
    if not named[h][g]: return "gene not named"
    ov = [any(c == r.koref1_chrom and a < r.koref1_end and b > r.koref1_start for c, a, b in iv[(h, g)]) for _, r in u.iterrows()]
    return "extra copy" if not any(ov) else ("model at the named gene" if all(ov) else "mixed")
for g, s in x.groupby("assigned_gene_name"):
    rows.append((g, kind(g, s, 1), kind(g, s, 2), s.koref1_chrom.iloc[0], glen[g], named[1][g], int((s.hap == "hap1").sum()), named[2][g], int((s.hap == "hap2").sum()), round(s.frac.min(), 2), round(s.grch38_ident.min(), 4), "|".join(s.special_group.unique())))
gl = pd.read_csv(P1 / "analyses/40_KnownIssues_Landscape/ref/gene_list_info.tsv", sep="\t").set_index("gene")
cv = collections.defaultdict(list)
for l in open(P1 / "analyses/40_KnownIssues_Landscape/ref/clinvar_gene_condition_source_id.tsv"):
    if l.startswith("#"): continue
    f = l.split("\t")
    if len(f) > 4 and f[1] and f[4] not in ("not specified", "not provided"): cv[f[1]].append(f[4])
YN = ["mandelker", "cosmic", "high_priority"]; NUM = ["ClinGen", "CPIC", "ACMG", "NCCN", "HTD"]      # yes/no columns and count columns of gene_list_info.tsv
def lists(g):
    if g not in gl.index: return ""
    r = gl.loc[g]; return "|".join([k for k in YN if str(r[k]).strip() == "yes"] + [k for k in NUM if str(r[k]).strip() not in ("", "0", "nan")])
rows = [r + (lists(r[0]), "; ".join(sorted(set(cv[r[0]]))[:3])) for r in rows]
o = pd.DataFrame(rows, columns="gene paternal_kind maternal_kind chrom gene_len paternal_named paternal_ulc maternal_named maternal_ulc min_cover min_identity special_group gene_lists clinvar_conditions".split())
o.to_csv(A / "results/medical_genes_ulc.tsv", sep="\t", index=False); print(o.drop(columns=["gene_len", "min_cover", "min_identity", "special_group"]).to_string())
