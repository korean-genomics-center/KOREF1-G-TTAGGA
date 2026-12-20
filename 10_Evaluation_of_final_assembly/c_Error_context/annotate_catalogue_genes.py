#!/usr/bin/env python3
"""Gene overlap per catalogue row (gene part of Tables/Supplementary/scripts/annotate_error_regions.py).

Same logic as the submitted script: chrom suffix stripped (chr10_Hap1 -> chr10), bedtools
intersect -wo against genes_hap{1,2}.bed (extract_genes.sh on the ULC-supplemented final GFF3,
05_merged_final/KOREF1_ASM_Hap{h}.CAT_liftoff_ULCsupplement.final.gff3), biotypes TE_derived /
artifact_spurious_ORF / orphan_ORF_unvalidated excluded, KOREF1_ASM_* ids mapped to the ULC
ortholog symbol. Also records, per row, the gene-overlap bp by gene group (for the
'dominated by' sentence), using the merged footprint of each group's genes within the row.

usage: annotate_catalogue_genes.py <catalogue.tsv> <out_prefix>
writes <out_prefix>.genes.tsv (catalogue + n_genes, genes, rDNA columns)
       <out_prefix>.pairs.tsv (row_id, gene, biotype, overlap_bp)
"""
import csv, subprocess, sys, collections, tempfile, os
from pathlib import Path

BT = "/path/to/KOREF/Resources/Tools/bedtools"
HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "work"
GENES = {h: WORK / f"genes_{h}.bed" for h in ("hap1", "hap2")}
ULC_TSV = "/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation/03_final/ulc_ortholog_annotation.tsv"
CENSAT = {h: f"/path/to/KOREF/Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{n}/FinalASM.KOREF_S1.Trio_Specific.hap{n}.Reordered.fasta.rm.cenSat.bed"
          for h, n in (("hap1", 1), ("hap2", 2))}
EXCLUDE_BIOTYPES = {"TE_derived", "artifact_spurious_ORF", "orphan_ORF_unvalidated"}

GENE_MAP = {}
for r in csv.DictReader(open(ULC_TSV), delimiter="\t"):
    nm = r["assigned_gene_name"]
    if nm and nm not in (".", "", r["gene_id"]):
        GENE_MAP[r["gene_id"]] = nm


def run(args):
    return subprocess.run(args, capture_output=True, text=True, check=True).stdout


def main(cat, prefix):
    rows = list(csv.DictReader(open(cat), delimiter="\t"))
    for i, r in enumerate(rows):
        r["_id"] = str(i)
    genes = collections.defaultdict(set)
    pairs = []
    rdna_bp = {}
    with tempfile.TemporaryDirectory(dir=WORK) as td:
        for hap in ("hap1", "hap2"):
            eb = os.path.join(td, f"e_{hap}.bed")
            with open(eb, "w") as fo:
                for r in rows:
                    if r["haplotype"] == hap:
                        fo.write(f'{r["chrom"].split("_")[0]}\t{r["start"]}\t{r["end"]}\t{r["_id"]}\n')
            for line in run([BT, "intersect", "-a", eb, "-b", str(GENES[hap]), "-wo"]).splitlines():
                p = line.split("\t")
                rid, gname, gbt, ov = p[3], p[7], p[8], int(p[9])
                if gbt in EXCLUDE_BIOTYPES:
                    continue
                gname = GENE_MAP.get(gname, gname)
                if gname and gname != ".":
                    genes[rid].add(gname)
                    pairs.append((rid, hap, gname, gbt, p[4], p[5], p[6], ov))
            # rDNA array (cenSat label 'rDNA') bp per row
            rb = os.path.join(td, f"rdna_{hap}.bed")
            with open(CENSAT[hap]) as fi, open(rb, "w") as fo:
                for line in fi:
                    p = line.split("\t")
                    if len(p) > 3 and p[3] == "rDNA":
                        fo.write("\t".join(p[:3]) + "\n")
            for line in run([BT, "coverage", "-a", eb, "-b", rb]).splitlines():
                p = line.split("\t")
                rdna_bp[p[3]] = int(p[5])
    with open(f"{prefix}.genes.tsv", "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(["row_id", "tool", "haplotype", "chrom", "start", "end", "error_type", "size_bp",
                    "rDNA_array_bp", "n_genes", "genes"])
        for r in rows:
            g = sorted(genes.get(r["_id"], []))
            w.writerow([r["_id"], r["tool"], r["haplotype"], r["chrom"], r["start"], r["end"], r["error_type"],
                        r["size_bp"], rdna_bp.get(r["_id"], 0), len(g), "; ".join(g)])
    with open(f"{prefix}.pairs.tsv", "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(["row_id", "haplotype", "gene", "biotype", "gene_chrom", "gene_start", "gene_end", "overlap_bp"])
        w.writerows(pairs)
    n = len(rows); ng = sum(1 for r in rows if genes.get(r["_id"]))
    print(f"{cat}: rows {n}; with >=1 gene {ng}; without {n - ng} ({100 * (n - ng) / n:.1f}%)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
