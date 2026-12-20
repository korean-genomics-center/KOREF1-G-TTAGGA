#!/usr/bin/env python3
"""Supplementary Table: QV of KOREF1 and published T2T assemblies by k-mer database and k.
Rows = assembly x database x k; columns = paternal / maternal / whole assembly, read set, recipe, source.
Illumina-only values are not listed. Comparator values: only those verified
against the original papers (qv_comparators_verified.tsv + extra_hifi_only.tsv when available)."""
from pathlib import Path
import pandas as pd

A = Path(__file__).resolve().parents[1]
d = pd.read_csv(A / "results/tables/qv_comparators_verified.tsv", sep="\t")
d = d[d.group != "former"].copy()
d["database"] = "Hybrid"
k28 = pd.read_csv("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/results/tables/qv_matrix.tsv", sep="\t")
h = k28[k28.read_set == "hifi"]
lv = {"hap1_paternal": "pat", "hap2_maternal": "mat", "diploid": "diploid"}
rows = [dict(assembly="KOREF1 (this study)", group="this_study", k=r.k, level=lv[r.haplotype], QV=round(r.QV, 2),
             kmer_db="PacBio HiFi (Sequel II + Revio, raw reads)", recipe="single platform", source="this study",
             verified_location="analysis 28", database="HiFi only") for r in h.itertuples()]
d = pd.concat([d, pd.DataFrame(rows)], ignore_index=True)
extra = A / "results/tables/extra_hifi_only.tsv"   # filled after literature check (same columns)
if extra.exists():
    x = pd.read_csv(extra, sep="\t"); x["database"] = "HiFi only"; d = pd.concat([d, x], ignore_index=True)
d["level"] = d.level.replace({"hapA": "hap (order n.s.)", "hapB": "hap (order n.s.)"})
d["k"] = d.k.astype(str).str.replace(".0", "", regex=False).replace({"nan": "n.s.", "NA": "n.s."})
order = ["KOREF1 (this study)", "HG002 Q100 v1.1", "T2T-YAO v2.0", "T2T-YAO v1.1 (re-scored in v2.0 paper)",
         "T2T-YAO v1.1 (original)", "T2T-CQ v3.2", "T2T-CHM13 v1.1", "I002C", "CN1 v0.8.1"]
out = []
for (asm, db, k), g in d.groupby(["assembly", "database", "k"], sort=False):
    def pick(levels):
        v = g[g.level.isin(levels)].QV.tolist()
        return "; ".join(f"{x:.2f}" for x in v) if v else "–"
    out.append({"Assembly": asm, "k-mer database": db, "k": k,
                "Paternal": pick(["pat"]), "Maternal": pick(["mat"]),
                "Haplotypes (assignment not stated)": pick(["hap (order n.s.)"]),
                "Whole assembly": pick(["diploid", "haploid"]),
                "Reads": g.kmer_db.iloc[0], "Recipe": g.recipe.iloc[0],
                "Source": g.source.iloc[0] + " — " + str(g.verified_location.iloc[0])})
t = pd.DataFrame(out)
t["_o"] = t.Assembly.map({a: i for i, a in enumerate(order)})
t["_d"] = t["k-mer database"].map({"Hybrid": 0, "HiFi only": 1})
t["_k"] = t.k.map({"31": 0, "21": 1}).fillna(2)
t = t.sort_values(["_o", "_d", "_k"]).drop(columns=["_o", "_d", "_k"])
if (t["Haplotypes (assignment not stated)"] == "–").all():
    t = t.drop(columns=["Haplotypes (assignment not stated)"])
t.to_csv(A / "results/tables/SuppTable_QV_KOREF1_vs_T2T.tsv", sep="\t", index=False)
print(t.drop(columns=["Reads", "Recipe", "Source"]).to_string(index=False))
