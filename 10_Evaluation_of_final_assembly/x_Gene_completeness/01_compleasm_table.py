"""Single-copy ortholog completeness (compleasm, primates_odb12) of KOREF1-G-TTAGGA and four other human T2T assemblies, as a table.
Replaces the bar chart of the submission (manuscript/publication/Figures/Supplementary/plot_FigureS9_busco.py), whose values it reproduces.
Per haplotype: the counts of compleasm's summary.txt. Diploid (both haplotypes pooled): an ortholog is complete and duplicated when the two
haplotypes hold at least two complete copies, complete and single-copy with one, fragmented when it is fragmented in either, else missing.
For each paternal haplotype, the script also counts how many of its missing orthologs are complete on chrX of the maternal haplotype.
Input : Results/KOREF_Assembly/Assembly_Evaluation/Compleasm_Evaluation/<assembly>/{summary.txt, primates_odb12/full_table.tsv} (read only)
Output: results/compleasm_table.tsv
"""
import os, re, csv
from collections import Counter
from pathlib import Path
R = os.environ.get("KOREF_ROOT", "/path/to/KOREF"); CE = Path(R) / "Results/KOREF_Assembly/Assembly_Evaluation/Compleasm_Evaluation"
LIN = "primates_odb12"; XSEQ = r"chrX|GWHGEYC00000023(\.1)?$"      # T2T-YAO v2.0 maternal: GWH accessions in chromosome order, the 23rd is chrX
Y = Path(__file__).resolve().parents[2] / "38_T2T_Quality_Comparison/results/compleasm"      # T2T-YAO v2.0, as in Table 4 (v1.1 until 2026-12-20)
OUT = Path(__file__).resolve().parents[1] / "results/compleasm_table.tsv"
DIP = [("KOREF1-G-TTAGGA", "Hap1", "Hap2"), ("CN1 v1.0.1", "CN1/Paternal", "CN1/Maternal"), ("T2T-YAO v2.0", Y / "YAO_v2.0_pat", Y / "YAO_v2.0_mat"), ("I002C v0.7", "I002C/Paternal", "I002C/Maternal")]

def summary(d):
    t = (CE / d / "summary.txt").read_text(); n = {k: int(re.search(rf"^{k}:[\d.]+%, (\d+)", t, re.M)[1]) for k in "SDFM"}; n["N"] = int(re.search(r"^N:(\d+)", t, re.M)[1]); return n

def table(d):
    comp, frag, seq = Counter(), set(), {}
    with open(CE / d / LIN / "full_table.tsv") as f:
        next(f)
        for c in csv.reader(f, delimiter="\t"):
            if c[1] in ("Single", "Duplicated"): comp[c[0]] += 1; seq.setdefault(c[0], set()).add(c[2])
            elif c[1] == "Fragmented": frag.add(c[0])
    return comp, frag, seq

rows = []
def add(asm, hap, n, xmiss=""):
    rows.append(dict(assembly=asm, haplotype=hap, single=n["S"], duplicated=n["D"], fragmented=n["F"], missing=n["M"], complete_pct=round((n["S"] + n["D"]) / n["N"] * 100, 2), missing_complete_on_maternal_chrX=xmiss))
for asm, p, m in DIP:
    sp, sm = summary(p), summary(m); assert sp["N"] == sm["N"] == 11834
    (cp, fp, _), (cm, fm, qm) = table(p), table(m); N = sp["N"]
    missp = N - len(set(cp) | fp)      # missing on the paternal haplotype
    onx = sum(1 for g in qm if g not in cp and g not in fp and cm[g] and any(re.search(XSEQ, s) for s in qm[g]))
    assert missp == sp["M"], (asm, missp, sp["M"])
    add(asm, "Paternal", sp, onx); add(asm, "Maternal", sm)
    g = set(cp) | set(cm) | fp | fm; d = Counter()
    for x in g: k = cp[x] + cm[x]; d["D" if k >= 2 else "S" if k == 1 else "F"] += 1
    d["M"] = N - sum(d.values()); d["N"] = N; add(asm, "Diploid (both haplotypes)", d)
    if asm == "KOREF1-G-TTAGGA": add("CHM13 v2.0", "Haploid", summary("CHM13_v2/Haploid"))
with open(OUT, "w") as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(*r.values(), sep="\t")
