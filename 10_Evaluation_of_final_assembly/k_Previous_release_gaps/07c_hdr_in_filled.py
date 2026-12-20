#!/usr/bin/env python3
"""07c — HDR sequence inside exactly placed N-gap intervals: class, and size of the previous-release counterpart.
Output: results/beds/KOREF1_hap{1,2}.HDR_in_filled_Ngaps.bed, results/tables/hdr_in_filled_{by_class,records}.tsv"""
import ast, sys
from collections import defaultdict
import pandas as pd
A = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
B = f"{A}/25_KOREFS1_Gap_Stratification"
ns = {}
for f in ("01_notal_stratify.py", "07_stratify_loci.py"):      # definitions only
    t = ast.parse(open(f"{B}/scripts/{f}").read())
    t.body = [n for n in t.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef)) or (f[:2] == "01" and isinstance(n, ast.Assign))]
    if f[:2] == "07":
        ns = {**ns, "ns": ns}
    exec(compile(t, f, "exec"), ns)
merge, inter, bp, CL = ns["merge"], ns["intersect"], ns["bp"], ns["CLASSES"]
L = pd.read_csv(f"{B}/results/tables/ngaps_lifted.tsv", sep="\t")
L = L[L.status.isin(["within", "between"]) & (L.r_end > L.r_start)]
rec, cl = [], []
for hap, meta in ns["HAPS"].items():
    part, _, _ = ns["partition"](hap)
    out = open(f"{B}/results/beds/KOREF1_{hap}.HDR_in_filled_Ngaps.bed", "w")
    for c in meta["chroms"]:
        g = L[(L.hap == hap) & (L.chrom == c)]
        iv = merge([[int(a), int(b)] for a, b in zip(g.r_start, g.r_end)])
        h = []
        for l in open(f"{A}/11_KOREF_S1_Comparison/perchr/{hap}/syri/{c}/koref1_vs_korefsv1_{hap}_{c}_syri.out"):
            p = l.rstrip("\n").split("\t")
            if p[10] != "HDR": continue
            s, e = int(p[1]) - 1, int(p[2]); o = bp(inter([[s, e]], iv)); h.append([s, e])
            if o >= 0.5 * (e - s):
                rec.append(dict(haplotype=meta["label"], chrom=c, start=s, end=e, koref1_bp=e - s, previous_bp=abs(int(p[7]) - int(p[6])) + 1))
        x = inter(merge(h), iv)
        for s, e in x: out.write(f"{c}\t{s}\t{e}\n")
        cl.append(dict(haplotype=meta["label"], chrom=c, total_bp=bp(x), **{k: bp(inter(x, part[c][k])) for k in CL}))
rec, cl = pd.DataFrame(rec), pd.DataFrame(cl)
rec.to_csv(f"{B}/results/tables/hdr_in_filled_records.tsv", sep="\t", index=False)
cl.to_csv(f"{B}/results/tables/hdr_in_filled_by_class.tsv", sep="\t", index=False)
s = cl.groupby("haplotype")[["total_bp"] + CL].sum(); s.loc["both"] = s.sum()
print((s / 1e6).round(2).to_string()); print((100 * s.div(s.total_bp, axis=0)).round(1).to_string())
print(rec.groupby("haplotype")[["koref1_bp", "previous_bp"]].agg(["size", "sum"]).to_string())
r = rec[["koref1_bp", "previous_bp"]].sum(); print("both", len(rec), r.to_dict())
print(rec.sort_values("koref1_bp", ascending=False).head(12).to_string())
