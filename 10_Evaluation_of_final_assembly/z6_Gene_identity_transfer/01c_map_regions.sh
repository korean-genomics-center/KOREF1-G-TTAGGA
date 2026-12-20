#!/bin/bash
# Map ULC genomic gene-regions -> CHM13 + GRCh38 (minimap2 asm20, colinear DNA).
# asm20 chosen empirically (CHM13 pass-rate asm20 991 > asm5 962 >> splice:hq 572).
set -euo pipefail
MM2=/path/to/KOREF/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2
STEP=/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation
Q=$STEP/00_query/ulc_gene_regions.fa
CHM13=/path/to/KOREF/Resources/ReferenceGenome/CHM13/chm13v2.0.fa
GRCH38=/path/to/KOREF/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa
T=48

echo "[$(date +%T)] asm20 region -> CHM13"
"$MM2" -t $T -cx asm20 --secondary=no "$CHM13" "$Q" \
    > "$STEP/01_paf/region_vs_chm13.paf" 2> "$STEP/logs/mm2_region_chm13.log"
echo "[$(date +%T)] CHM13 $(wc -l < "$STEP/01_paf/region_vs_chm13.paf") lines"

echo "[$(date +%T)] asm20 region -> GRCh38"
"$MM2" -t $T -cx asm20 --secondary=no "$GRCH38" "$Q" \
    > "$STEP/01_paf/region_vs_grch38.paf" 2> "$STEP/logs/mm2_region_grch38.log"
echo "[$(date +%T)] GRCh38 $(wc -l < "$STEP/01_paf/region_vs_grch38.paf") lines"
echo "[$(date +%T)] REGION MAPPING DONE"
