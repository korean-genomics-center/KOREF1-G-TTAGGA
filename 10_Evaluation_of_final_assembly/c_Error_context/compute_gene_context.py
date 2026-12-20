#!/usr/bin/env python3
"""Gene / CDS / cCRE context of the error-interval sets, old vs new.

Interval sets (per-haplotype FASTA names; hap1 = paternal, hap2 = maternal):
  cat_old        Table S4 per-tool catalogue as submitted (2,510 rows)       work/catalogue_old.tsv
  cat_new        Table S4 catalogue with run-02 Flagger rows (2,504 rows)      work/catalogue_run02.tsv
  conc_old       concordant (>=2 tools) called bases, submitted set (153 loci, 13.48 Mb)
                 = analyses/22 work/errset_orig_nosexfix/known_issues
  conc_new       concordant called bases, run-02 + NucFlag chrX/Y fix (157 loci, 13.52 Mb)
                 = analyses/22 results/tables/known_issues
  conc_new_lc    conc_new called bases U the two low_confidence_placement intervals
  lowconf        the two low_confidence_placement intervals only

Feature classes (identical to the submitted fig2/S12 analysis): FeatureStratifiedIntegrity
work/hap{h}/classes/{CDS,cCRE,gene_body}.bed (CDS / gene from the liftoff_final GFF3, cCRE =
ENCODE SCREEN v4 lifted to KOREF1). Bases are merged per class and per interval set, pooled over
both haplotypes. "Genes" for interval counts = genes_hap{h}.bed (ULC-supplemented final GFF3,
bona-fide biotypes, as in annotate_error_regions.py).

Writes results/tables/feature_bp_outside_by_set.tsv, concordant_loci_genes.tsv,
gene_overlap_composition.tsv, lowconf_interval_content.tsv and prints a summary.
"""
import csv, collections, subprocess, os, tempfile
from pathlib import Path

BT = "/path/to/KOREF/Resources/Tools/bedtools"
HERE = Path(__file__).resolve().parent
BASE = HERE.parent
WORK, RES = BASE / "work", BASE / "results/tables"
P1 = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource")
A22 = P1 / "analyses/22_Flagger_SecPhase_KnownIssues"
KI = {"conc_old": A22 / "work/errset_orig_nosexfix/known_issues", "conc_new": A22 / "results/tables/known_issues"}
CLS = Path("/path/to/KOREF/Results/KOREF_Genomics/Assembly_QC/FeatureStratifiedIntegrity/work")
CENSAT = {h: f"/path/to/KOREF/Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{h}/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta.rm.cenSat.bed" for h in (1, 2)}
GENES = {h: WORK / f"genes_hap{h}.bed" for h in (1, 2)}
ULC_TSV = "/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv"
EXCLUDE = {"TE_derived", "artifact_spurious_ORF", "orphan_ORF_unvalidated"}
LOWCONF = [  # (hap, chrom, start, end, id, note)
    (1, "chr13", 0, 2588786, "KI_P_LC1", "restored distal p-arm; reduced unique-read support, chimeric-like (analysis 21/27)"),
    (1, "chr22", 4228000, 4445000, "KI_P_LC2", "unsupported join proximal of the first rDNA array (analysis 21/27)"),
    (1, "chr15", 0, 2395397, "KI_P_LC3", "distal p-arm sharing 98% of 31-mers with pat chr13 distal; reduced unique-read support (analysis 30)"),
]
FEATS = ("CDS", "cCRE", "gene_body")
RDNA_MIR = ("MIR6724", "MIR3648", "MIR3687")   # miRNAs annotated inside the 45S rDNA unit
TMP = tempfile.mkdtemp(dir=WORK)

GENE_MAP = {}
for r in csv.DictReader(open(ULC_TSV), delimiter="\t"):
    if r["assigned_gene_name"] not in (".", "", r["gene_id"]):
        GENE_MAP[r["gene_id"]] = r["assigned_gene_name"]


def sh(args):
    return subprocess.run(args, capture_output=True, text=True, check=True).stdout


def write_bed(path, rows):
    with open(path, "w") as fo:
        for r in sorted(rows, key=lambda x: (x[0], int(x[1]), int(x[2]))):
            fo.write("\t".join(map(str, r)) + "\n")
    return path


def merged(path):
    out = path + ".m"
    with open(out, "w") as fo:
        fo.write(sh([BT, "merge", "-i", path]))
    return out


def bp(path):
    return sum(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in open(path) if l.strip())


# ---------------- interval sets ----------------
def catalogue_rows(tsv, h):
    return [(r["chrom"].split("_")[0], r["start"], r["end"], f"row{i}")
            for i, r in enumerate(csv.DictReader(open(tsv), delimiter="\t")) if r["haplotype"] == f"hap{h}"]


def called_rows(key, h):
    return [tuple(l.rstrip("\n").split("\t")[:4]) for l in open(KI[key] / f"known_issues.hap{h}.called_bases.bed") if not l.startswith("#")]


def loci_rows(key, h):
    return [tuple(l.rstrip("\n").split("\t")) for l in open(KI[key] / f"known_issues.hap{h}.loci.bed") if not l.startswith("#")]


lc_rows = {h: [(c, s, e, i) for hh, c, s, e, i, _ in LOWCONF if hh == h] for h in (1, 2)}
SETS = {
    "cat_old": {h: catalogue_rows(WORK / "catalogue_old.tsv", h) for h in (1, 2)},
    "cat_new": {h: catalogue_rows(WORK / "catalogue_run02.tsv", h) for h in (1, 2)},
    "conc_old": {h: called_rows("conc_old", h) for h in (1, 2)},
    "conc_new": {h: called_rows("conc_new", h) for h in (1, 2)},
    "conc_new_lc": {h: called_rows("conc_new", h) + lc_rows[h] for h in (1, 2)},
    "lowconf": lc_rows,
    "conc_old_locispan": {h: [r[:3] + (r[6],) for r in loci_rows("conc_old", h)] for h in (1, 2)},
    "conc_new_locispan": {h: [r[:3] + (r[6],) for r in loci_rows("conc_new", h)] for h in (1, 2)},
}

# ---------------- feature classes (merged once) ----------------
FM = {}
for h in (1, 2):
    for f in FEATS:
        p = os.path.join(TMP, f"{f}.{h}.bed")
        with open(p, "w") as fo:
            fo.write(sh(["sort", "-k1,1", "-k2,2n", str(CLS / f"hap{h}/classes/{f}.bed")]))
        FM[(f, h)] = merged(p)
FTOT = {f: sum(bp(FM[(f, h)]) for h in (1, 2)) for f in FEATS}

# ---------------- 1. feature bp outside each set ----------------
out = []
for name, per in SETS.items():
    row = {"set": name, "n_intervals": sum(len(per[h]) for h in (1, 2))}
    mp = {}
    for h in (1, 2):
        mp[h] = merged(write_bed(os.path.join(TMP, f"{name}.{h}.bed"), [r[:3] for r in per[h]]))
    row["merged_bp"] = sum(bp(mp[h]) for h in (1, 2))
    for f in FEATS:
        inside = sum(bp_ for h in (1, 2) for bp_ in [sum(int(l.split()[2]) - int(l.split()[1]) for l in sh([BT, "intersect", "-a", FM[(f, h)], "-b", mp[h]]).splitlines())])
        row[f"{f}_bp_total"] = FTOT[f]
        row[f"{f}_bp_in"] = inside
        row[f"{f}_pct_outside"] = round(100 * (1 - inside / FTOT[f]), 4)
    out.append(row)
with open(RES / "feature_bp_outside_by_set.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
FEAT_OUT = {r["set"]: r for r in out}

# ---------------- 2. genes per unit (loci / lowconf intervals) ----------------
def gene_hits(rows, h, tag):
    """{unit_id: {gene: (biotype, overlap_bp)}} for genes overlapping the unit's intervals."""
    p = write_bed(os.path.join(TMP, f"g_{tag}.{h}.bed"), rows)
    hits = collections.defaultdict(dict)
    for l in sh([BT, "intersect", "-a", p, "-b", str(GENES[h]), "-wo"]).splitlines():
        q = l.split("\t")
        uid, gname, gbt, ov = q[3], q[7], q[8], int(q[9])
        if gbt in EXCLUDE or gname in ("", "."):
            continue
        gname = GENE_MAP.get(gname, gname)
        b, o = hits[uid].get(gname, (gbt, 0))
        hits[uid][gname] = (gbt, o + ov)
    return hits


def rdna_bp_per_unit(rows, h, tag):
    rb = os.path.join(TMP, f"rdna.{h}.bed")
    if not os.path.exists(rb):
        write_bed(rb, [tuple(l.split("\t")[:3]) for l in open(CENSAT[h]) if len(l.split("\t")) > 3 and l.split("\t")[3] == "rDNA"])
    p = write_bed(os.path.join(TMP, f"r_{tag}.{h}.bed"), rows)
    res = collections.Counter()
    for l in sh([BT, "intersect", "-a", p, "-b", rb]).splitlines():
        q = l.split("\t"); res[q[3]] += int(q[2]) - int(q[1])
    return res


def is_rdna_gene(g, bt):
    return bt == "rRNA" or g.startswith("RNA45S") or g.startswith(RDNA_MIR)


comp_rows, loci_out = [], []
for key in ("conc_old", "conc_new"):
    for h in (1, 2):
        loci = loci_rows(key, h)
        called = called_rows(key, h)
        hits_c = gene_hits(called, h, f"{key}c")
        hits_s = gene_hits([r[:3] + (r[6],) for r in loci], h, f"{key}s")
        rd = rdna_bp_per_unit(called, h, key)
        cbp = collections.Counter()
        for r in called:
            cbp[r[3]] += int(r[2]) - int(r[1])
        for r in loci:
            lid = r[6]
            gc = hits_c.get(lid, {})
            loci_out.append(dict(set=key, hap=f"hap{h}", locus_id=lid, chrom=r[0], start=r[1], end=r[2],
                                 region_class=r[8], called_bp=cbp[lid], rDNA_array_bp_in_called=rd[lid],
                                 n_genes_called=len(gc), n_genes_span=len(hits_s.get(lid, {})),
                                 n_protein_coding_called=sum(1 for g, (b, o) in gc.items() if b == "protein_coding"),
                                 has_rDNA_gene=int(any(is_rdna_gene(g, b) for g, (b, o) in gc.items())),
                                 genes_called="; ".join(sorted(gc)),
                                 genes_span="; ".join(sorted(hits_s.get(lid, {})))))
with open(RES / "concordant_loci_genes.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(loci_out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(loci_out)

# lowconf intervals: content
lc_out = []
for hh, c, s, e, lid, note in LOWCONF:
    gh = gene_hits([(c, s, e, lid)], hh, f"lc_{lid}")[lid]
    d = dict(locus_id=lid, hap=f"hap{hh}", chrom=c, start=s, end=e, length=e - s, note=note)
    one = merged(write_bed(os.path.join(TMP, f"one_{lid}.bed"), [(c, s, e)]))
    for f in FEATS:
        d[f"{f}_bp"] = sum(int(l.split()[2]) - int(l.split()[1]) for l in sh([BT, "intersect", "-a", FM[(f, hh)], "-b", one]).splitlines())
    d["rDNA_array_bp"] = rdna_bp_per_unit([(c, s, e, lid)], hh, f"lc{lid}")[lid]
    for key in ("conc_new",):
        for kind, rows in (("loci_span", [r[:3] for r in loci_rows(key, hh)]), ("called_bases", [r[:3] for r in called_rows(key, hh)])):
            m = merged(write_bed(os.path.join(TMP, f"cov_{lid}_{kind}.bed"), rows))
            d[f"covered_by_157_{kind}_bp"] = sum(int(l.split()[2]) - int(l.split()[1]) for l in sh([BT, "intersect", "-a", one, "-b", m]).splitlines())
            d[f"covered_by_157_{kind}_pct"] = round(100 * d[f"covered_by_157_{kind}_bp"] / (e - s), 2)
    d["n_genes"] = len(gh)
    d["n_protein_coding"] = sum(1 for g, (b, o) in gh.items() if b == "protein_coding")
    d["genes"] = "; ".join(f"{g}({b})" for g, (b, o) in sorted(gh.items()))
    lc_out.append(d)
with open(RES / "lowconf_interval_content.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(lc_out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(lc_out)

# ---------------- 3. composition of gene-overlapping units ----------------
FAMS = {"PKD1/PKD1P": ("PKD1",), "POTE": ("POTE",), "NPIP": ("NPIP",), "CT47": ("CT47",)}


def composition(label, units):
    """units: list of dict(id, bp, rdna_bp, genes{g:(bt,ov)}). Summarise those with >=1 gene."""
    gu = [u for u in units if u["genes"]]
    tot = sum(u["bp"] for u in gu); rd = sum(u["rdna_bp"] for u in gu)
    rg = [u for u in gu if any(is_rdna_gene(g, b) for g, (b, o) in u["genes"].items())]
    mir = [u for u in gu if any(g.startswith(RDNA_MIR) for g in u["genes"])]
    d = dict(set=label, n_units=len(units), n_with_gene=len(gu), n_without_gene=len(units) - len(gu),
             pct_without_gene=round(100 * (len(units) - len(gu)) / len(units), 1) if units else 0,
             bp_units_with_gene=tot, rDNA_array_bp=rd, pct_rDNA_array=round(100 * rd / tot, 1) if tot else 0,
             n_units_touching_rDNA_array=sum(1 for u in gu if u["rdna_bp"] > 0),
             n_units_with_rRNA_or_rDNA_miRNA=len(rg), bp_units_with_rRNA_or_rDNA_miRNA=sum(u["bp"] for u in rg),
             pct_bp_units_with_rRNA_or_rDNA_miRNA=round(100 * sum(u["bp"] for u in rg) / tot, 1) if tot else 0,
             n_units_with_rDNA_miRNA=len(mir),
             n_units_with_protein_coding=sum(1 for u in gu if any(b == "protein_coding" for b, o in u["genes"].values())))
    for fam, pre in FAMS.items():
        us = [u for u in gu if any(g.startswith(pre) for g in u["genes"])]
        names = sorted({g for u in us for g in u["genes"] if g.startswith(pre)})
        d[f"n_units_{fam}"] = len(us)
        d[f"genes_{fam}"] = ",".join(names)
    return d


def cat_units(prefix):
    g = list(csv.DictReader(open(WORK / f"{prefix}.genes.tsv"), delimiter="\t"))
    gen = collections.defaultdict(dict)
    for x in csv.DictReader(open(WORK / f"{prefix}.pairs.tsv"), delimiter="\t"):
        b, o = gen[x["row_id"]].get(x["gene"], (x["biotype"], 0))
        gen[x["row_id"]][x["gene"]] = (x["biotype"], o + int(x["overlap_bp"]))
    return [dict(id=r["row_id"], bp=int(r["size_bp"]), rdna_bp=int(r["rDNA_array_bp"]), genes=gen.get(r["row_id"], {})) for r in g]


def conc_units(key, extra=()):
    us = []
    for h in (1, 2):
        called = called_rows(key, h)
        hc = gene_hits(called, h, f"cu{key}")
        rd = rdna_bp_per_unit(called, h, f"cu{key}")
        cbp = collections.Counter()
        for r in called:
            cbp[r[3]] += int(r[2]) - int(r[1])
        for lid in cbp:
            us.append(dict(id=lid, bp=cbp[lid], rdna_bp=rd[lid], genes=hc.get(lid, {})))
    for hh, c, s, e, lid, note in extra:
        gh = gene_hits([(c, s, e, lid)], hh, f"cx{lid}")
        us.append(dict(id=lid, bp=e - s, rdna_bp=rdna_bp_per_unit([(c, s, e, lid)], hh, f"cx{lid}")[lid], genes=gh.get(lid, {})))
    return us


comp = [composition("cat_old", cat_units("old")), composition("cat_new", cat_units("run02")),
        composition("conc_old", conc_units("conc_old")), composition("conc_new", conc_units("conc_new")),
        composition("conc_new_lc", conc_units("conc_new", LOWCONF))]
with open(RES / "gene_overlap_composition.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(comp[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(comp)

for r in out:
    print(f'{r["set"]:18s} n={r["n_intervals"]:5d} merged={r["merged_bp"]:>11,}  CDS out {r["CDS_pct_outside"]:.4f}  cCRE out {r["cCRE_pct_outside"]:.4f}  gene_body out {r["gene_body_pct_outside"]:.4f}')
for d in comp:
    print({k: v for k, v in d.items()})
for d in lc_out:
    print(d)
subprocess.run(["rm", "-rf", TMP])
