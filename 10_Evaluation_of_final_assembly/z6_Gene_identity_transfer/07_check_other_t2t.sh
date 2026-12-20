#!/bin/bash
# Map the G0061361 PRKRA-retrocopy 942 bp region to other T2T assemblies to test
# whether the (intronless) retrocopy INSERTION is shared or KOREF1-specific.
# A retrocopy is PRESENT only if the whole 942 bp maps colinearly (intron-free);
# the multi-exon parent on chr2 maps only as fragmented exon blocks.
set -euo pipefail
MM2=/path/to/KOREF/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2
STEP=/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation
Q=$STEP/00_query/G0061361.fa
OUT=$STEP/07_other_t2t; mkdir -p "$OUT"
R=/path/to/KOREF/Resources/ReferenceGenome
A=/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly

declare -A ASM=(
 [CN1_pat]=$R/CN1/CN1_pat.v1.0.1.fasta
 [CN1_mat]=$R/CN1/CN1_mat.v1.0.1.fasta
 [YAO_pat]=$R/T2T_YAO/T2T_Yao_pat_v2.0.fasta
 [YAO_mat]=$R/T2T_YAO/T2T_Yao_mat_v2.0.fasta
 [HG002_pat]=$R/HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna
 [HG002_mat]=$R/HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna
 [I002C_pat]=$R/I002C/I002C_Paternal_v0.7.fasta
 [I002C_mat]=$R/I002C/I002C_Maternal_v0.7.fasta
 [KOREF1_hap1]=$A/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta
 [KOREF1_hap2]=$A/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta
)
for name in "${!ASM[@]}"; do
  ( "$MM2" -t 6 -cx asm20 --secondary=no "${ASM[$name]}" "$Q" \
        > "$OUT/${name}.paf" 2> "$OUT/${name}.log" && echo "[$(date +%T)] done $name" ) &
done
wait
echo "[$(date +%T)] ALL T2T MAPPING DONE"
