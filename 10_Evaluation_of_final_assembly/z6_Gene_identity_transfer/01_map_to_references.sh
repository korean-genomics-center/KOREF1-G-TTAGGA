#!/bin/bash
# Map ULC spliced cDNA -> CHM13 v2.0 and GRCh38 genomes (minimap2 splice).
# Primary alignment only; PAF output (col10/11 = nmatch/alnlen for identity).
set -euo pipefail

MM2=/path/to/KOREF/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2
NG=/path/to/KOREF/Results/KOREF_Genomics/NovelGenes
STEP=$NG/09_ulc_ortholog_annotation
QUERY=$NG/08_ulc_protein_redesign/01_orf_prediction/transcripts_hap_prefixed.fa
CHM13=/path/to/KOREF/Resources/ReferenceGenome/CHM13/chm13v2.0.fa
GRCH38=/path/to/KOREF/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa
THREADS=48
PAF=$STEP/01_paf
LOG=$STEP/logs

echo "[$(date +%T)] minimap2 splice:hq  ULC -> CHM13"
"$MM2" -t $THREADS -x splice:hq --secondary=no "$CHM13" "$QUERY" \
    > "$PAF/ulc_vs_chm13.paf" 2> "$LOG/minimap2_chm13.log"
echo "[$(date +%T)] CHM13 done: $(wc -l < "$PAF/ulc_vs_chm13.paf") PAF lines"

echo "[$(date +%T)] minimap2 splice:hq  ULC -> GRCh38"
"$MM2" -t $THREADS -x splice:hq --secondary=no "$GRCH38" "$QUERY" \
    > "$PAF/ulc_vs_grch38.paf" 2> "$LOG/minimap2_grch38.log"
echo "[$(date +%T)] GRCh38 done: $(wc -l < "$PAF/ulc_vs_grch38.paf") PAF lines"
echo "[$(date +%T)] ALL MAPPING DONE"
