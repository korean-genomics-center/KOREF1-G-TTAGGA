#!/bin/bash
# Extract just the gene-feature records from the two reference GFF3s into small
# TSV caches (chrom, start, end, strand, gene_name, biotype, ref_gene_id) so the
# transfer step does not re-stream the multi-GB GFFs.
set -euo pipefail

REF=/path/to/KOREF/Resources/ReferenceGenome
OUT=/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation/02_reference_genes

CHM13_GFF=$REF/CHM13/Gene_Annotation/chm13.draft_v2.0.gene_annotation.gff3
GRCH38_GFF=$REF/GRCh38/GENCODE_v49/gencode.v49.primary_assembly.annotation.gff3

# CHM13: gene_biotype=, gene_name=, source_gene=ENSG
echo "[$(date +%T)] extract CHM13 genes"
awk -F'\t' 'BEGIN{OFS="\t"; print "chrom","start","end","strand","gene_name","biotype","ref_gene_id"}
  $3=="gene"{
    a=$9; bt="."; gn="."; sg=".";
    if(match(a,/gene_biotype=[^;]+/)){bt=substr(a,RSTART+13,RLENGTH-13)}
    if(match(a,/gene_name=[^;]+/)){gn=substr(a,RSTART+10,RLENGTH-10)}
    if(match(a,/source_gene=[^;]+/)){sg=substr(a,RSTART+12,RLENGTH-12)}
    print $1,$4,$5,$7,gn,bt,sg
  }' "$CHM13_GFF" > "$OUT/chm13_genes.tsv"
echo "  CHM13 genes: $(($(wc -l < "$OUT/chm13_genes.tsv")-1))"

# GRCh38 GENCODE: gene_type=, gene_name=, gene_id=ENSG
echo "[$(date +%T)] extract GRCh38 genes"
awk -F'\t' 'BEGIN{OFS="\t"; print "chrom","start","end","strand","gene_name","biotype","ref_gene_id"}
  $3=="gene"{
    a=$9; bt="."; gn="."; gid=".";
    if(match(a,/gene_type=[^;]+/)){bt=substr(a,RSTART+10,RLENGTH-10)}
    if(match(a,/gene_name=[^;]+/)){gn=substr(a,RSTART+10,RLENGTH-10)}
    if(match(a,/gene_id=[^;]+/)){gid=substr(a,RSTART+8,RLENGTH-8)}
    print $1,$4,$5,$7,gn,bt,gid
  }' "$GRCH38_GFF" > "$OUT/grch38_genes.tsv"
echo "  GRCh38 genes: $(($(wc -l < "$OUT/grch38_genes.tsv")-1))"
echo "[$(date +%T)] done"
