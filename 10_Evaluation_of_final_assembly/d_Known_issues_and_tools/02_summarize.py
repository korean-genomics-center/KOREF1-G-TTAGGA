#!/usr/bin/env python3
"""Summary tables from results/tables/nucflag_calls_annotated.tsv.gz.

bp values are MERGED bases (overlapping calls of the same set counted once); call counts use
the per-call exclusive class (class with the most overlapping bp; ties broken by priority).
Platform 'HiFi+ONT' = union of the two platforms' calls (bp merged across platforms; the call
count is the sum of both platforms' calls).
"""
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
ann_mod = importlib.import_module("01_annotate_nucflag")

OUT = ann_mod.OUT
CLASSES = ann_mod.CLASSES
TYPE_ORDER = ["collapse", "misjoin", "false_dup", "het_or_mismap", "mismatch", "insertion", "deletion",
              "low_quality", "softclip", "homopolymer", "dinucleotide", "simple_repeat", "other_repeat"]
GROUP_ORDER = ["structural", "het_or_mismap", "base_level", "repeat_context", "all_noncorrect"]
CHR_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def measure(sub, ann, haps):
    """Merged bp per class and in KI sets for a call subset."""
    res = defaultdict(int)
    for (h, c), g in sub.groupby(["hap", "chrom"]):
        if h not in haps:
            continue
        a = ann[h][c]
        for s, e in ann_mod.merge(list(zip(g["start"], g["end"]))):
            res["bp"] += e - s
            for k in CLASSES:
                res[k] += a["cls"][k].ov(s, e)
            for k in ("loci157", "ki_v3", "called", "lc_any", "minor_censat", "ct"):
                res[k] += a[k].ov(s, e)
    return res


def main():
    df = pd.read_csv(OUT / "nucflag_calls_annotated.tsv.gz", sep="\t")
    ann = {h: ann_mod.build_annotation(h) for h in (1, 2)}
    plats = {"HiFi": ["HiFi"], "ONT": ["ONT"], "HiFi+ONT": ["HiFi", "ONT"]}
    hapsets = {"1": [1], "2": [2], "both": [1, 2]}

    long_rows, ki_rows = [], []
    for pl, pls in plats.items():
        dpl = df[df["platform"].isin(pls)]
        sets = [("type", t, dpl[dpl["type"] == t]) for t in TYPE_ORDER] + \
               [("group", g, dpl if g == "all_noncorrect" else dpl[dpl["type_group"] == g]) for g in GROUP_ORDER]
        for level, name, sub in sets:
            for hs, hl in hapsets.items():
                s2 = sub[sub["hap"].isin(hl)]
                m = measure(s2, ann, hl)
                ncls = s2["class"].value_counts()
                for k in CLASSES:
                    long_rows.append({"platform": pl, "hap": hs, "level": level, "type": name, "class": k,
                                      "n_calls": int(ncls.get(k, 0)), "bp": m[k],
                                      "pct_of_bp": round(100 * m[k] / m["bp"], 3) if m["bp"] else 0.0})
                n_loci = int((s2["bp_in_157_loci"] > 0).sum())
                ki_rows.append({"platform": pl, "hap": hs, "level": level, "type": name,
                                "n_calls": len(s2), "n_calls_overlapping_157_loci": n_loci,
                                "pct_calls_overlapping_157_loci": round(100 * n_loci / len(s2), 2) if len(s2) else 0.0,
                                "bp": m["bp"],
                                "bp_in_157_loci": m["loci157"], "pct_bp_in_157_loci": round(100 * m["loci157"] / m["bp"], 2) if m["bp"] else 0.0,
                                "bp_in_KI_v3": m["ki_v3"], "pct_bp_in_KI_v3": round(100 * m["ki_v3"] / m["bp"], 2) if m["bp"] else 0.0,
                                "bp_in_called_bases": m["called"], "pct_bp_in_called_bases": round(100 * m["called"] / m["bp"], 2) if m["bp"] else 0.0,
                                "bp_in_LC_intervals": m["lc_any"],
                                "bp_in_minor_cenSat_not_in_CenSat": m["minor_censat"], "bp_in_ct_transition": m["ct"]})
    long = pd.DataFrame(long_rows)
    long.to_csv(OUT / "class_by_type_long.tsv", sep="\t", index=False)
    pd.DataFrame(ki_rows).to_csv(OUT / "known_issues_overlap.tsv", sep="\t", index=False)

    # wide, wide: counts and bp per type x class x haplotype (per platform)
    wide = long.pivot_table(index=["platform", "hap", "level", "type"], columns="class",
                            values=["n_calls", "bp"], aggfunc="sum")
    wide = wide.reindex(columns=pd.MultiIndex.from_product([["n_calls", "bp"], CLASSES]))
    wide.columns = [f"{a}_{b}" for a, b in wide.columns]
    wide["n_calls_total"] = wide[[f"n_calls_{k}" for k in CLASSES]].sum(axis=1)
    wide["bp_total"] = wide[[f"bp_{k}" for k in CLASSES]].sum(axis=1)
    wide = wide.reset_index()
    order = {t: i for i, t in enumerate(TYPE_ORDER + GROUP_ORDER)}
    wide["_o"] = wide["type"].map(order)
    wide["_p"] = wide["platform"].map({"HiFi": 0, "ONT": 1, "HiFi+ONT": 2})
    wide["_h"] = wide["hap"].map({"1": 0, "2": 1, "both": 2})
    wide = wide.sort_values(["_p", "_h", "_o"]).drop(columns=["_o", "_p", "_h"])
    wide.to_csv(OUT / "class_by_type_wide.tsv", sep="\t", index=False)

    # per-chromosome totals
    rows = []
    for pl, pls in plats.items():
        dpl = df[df["platform"].isin(pls)]
        for h in (1, 2):
            for c, a in ann[h].items():
                if not c.startswith("chr"):
                    continue
                r = {"platform": pl, "hap": h, "parent": "paternal" if h == 1 else "maternal",
                     "chrom": c, "chrom_diploid": c if c in ("chrX", "chrY") else f"{c}_Hap{h}", "chrom_len": a["len"]}
                sub = dpl[(dpl["hap"] == h) & (dpl["chrom"] == c)]
                for g in GROUP_ORDER:
                    sg = sub if g == "all_noncorrect" else sub[sub["type_group"] == g]
                    m = measure(sg, ann, [h])
                    r[f"n_{g}"] = len(sg)
                    r[f"bp_{g}"] = m["bp"]
                    if g == "structural":
                        for k in CLASSES:
                            r[f"structural_bp_{k}"] = m[k]
                        r["structural_bp_in_157_loci"] = m["loci157"]
                rows.append(r)
    pc = pd.DataFrame(rows)
    pc["_c"] = pc["chrom"].map({c: i for i, c in enumerate(CHR_ORDER)})
    pc.sort_values(["platform", "hap", "_c"]).drop(columns="_c").to_csv(OUT / "per_chromosome_totals.tsv", sep="\t", index=False)
    print("wrote tables to", OUT)


if __name__ == "__main__":
    main()
