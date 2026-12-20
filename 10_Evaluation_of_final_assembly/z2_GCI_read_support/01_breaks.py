#!/usr/bin/env python3
"""Where the read-supported continuity of KOREF1 breaks (GCI 0-depth intervals): HiFi alone, ONT alone, both. Sequence class, base composition, genes, known-issues track."""
import gzip, re, collections
from pathlib import Path
import pysam, pandas as pd
P1 = Path(__file__).resolve().parents[3]; O = P1 / "analyses/51_GCI_ReadSupport/results"; Z = P1 / "docs/revision_R1/ZENODO_KOREF1_release/release"
G = Path("/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result")
def bed(p):
    d = collections.defaultdict(list)
    for l in gzip.open(p, "rt"):
        f = l.rstrip("\n").split("\t")
        if l[0] != "#" and len(f) > 2 and f[1].isdigit(): d[f[0]].append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
    return d
def ov(L, a, b): return [(max(s, a), min(e, b), n) for s, e, n in L if s < b and e > a]
def ulen(iv):
    t, c = 0, -1
    for s, e, *_ in sorted(iv): t += max(0, e - max(s, c)); c = max(c, e)
    return t
rows = []
for h, tag in ((1, "p0a"), (2, "m0a")):
    f = f"{G}/Hap{h}/GCI_Result.hap{h}.HiFi_ONT.Winnowmap2_Minimap2.triobin_{tag}"; fa = pysam.FastaFile(str(Z / f"assembly/KOREF1_HAP{h}.fa.gz")); ln = dict(zip(fa.references, fa.lengths))
    gl = {m[1]: int(m[2]) for m in re.finditer(r"^(chr\w+)\t(\d+)\t", open(f + ".gci").read(), re.M)}; print(f"hap{h}: GCI lengths equal the final assembly:", gl == ln, len(ln))
    cs = bed(Z / f"annotation/centromeric_satellite/KOREF1_HAP{h}.censat.bed.gz"); sd = bed(Z / f"annotation/segmental_duplications/KOREF1_HAP{h}.sd_identity_gt90.merged.bed.gz"); ki = bed(Z / f"quality_control/known_issues/KOREF1_HAP{h}.known_issues.bed.gz")
    ge = collections.defaultdict(list)
    for l in gzip.open(Z / f"annotation/genes/KOREF1_HAP{h}.genes.gff3.gz", "rt"):
        q = l.split("\t")
        if len(q) > 8 and q[2] == "gene" and "biotype=protein_coding" in q[8]: ge[q[0]].append((int(q[3]) - 1, int(q[4]), re.search(r"gene_name=([^;\n]+)", q[8])[1]))
    for t, name in (("hifi", "HiFi"), ("nano", "ONT"), ("two_type", "both")):
        for l in open(f"{f}_{t}.0.depth.bed"):
            c, a, b = l.split()[:3]; a, b = int(a), int(b); s = fa.fetch(c, a, b).upper(); w = fa.fetch(c, max(0, a - 500), b + 500).upper(); k = collections.Counter()
            for x, y, n in ov(cs[c], a, b): k[re.split(r"[_(]", n)[0]] += y - x
            end = a < 1000 or b > ln[c] - 1000
            rows.append([h, name, c, a, b, b - a, "end" if end else "internal", k.most_common(1)[0][0] if k else "", sum(k.values()), ulen(ov(sd[c], a, b)), round(100 * (s.count("G") + s.count("C")) / max(1, len(s)), 1),
                         round(100 * max(w.count("G") + w.count("A"), w.count("C") + w.count("T")) / len(w), 1), ulen(ov(ki[c], a, b)), ",".join(sorted({n for *_, n in ov(ge[c], a, b)}))])
D = pd.DataFrame(rows, columns="hap reads chrom start end bp place satellite satellite_bp sd_bp gc purine_max known_issues_bp genes".split()); D.to_csv(O / "breaks.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400); pd.set_option("display.max_columns", 30); pd.set_option("display.max_colwidth", 40)
I = D[D.place == "internal"]; print(D.groupby(["reads", "hap", "place"]).bp.agg(["count", "sum", "median"])); print(D[D.reads == "both"].to_string()); H = I[I.reads == "HiFi"]
print(H.groupby(["hap", "satellite"]).bp.agg(["count", "sum", "median"]).to_string()); print("HiFi internal: purine_max", H.purine_max.describe().to_string(), "gc", H.gc.describe().to_string()); print("HiFi non-satellite with genes", H[(H.satellite == "") & (H.genes != "")].to_string())
