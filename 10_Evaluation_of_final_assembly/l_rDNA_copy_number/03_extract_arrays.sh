#!/bin/bash
# Extract the 11 assembled canonical rDNA arrays (exact CenSat rDNA intervals, BED-style 0-based start) and
# array +/- 300 kb flank windows; align the KY962518 unit to the arrays (array = query, unit = target),
# so each unit copy inside an array becomes its own primary/supplementary chain.
# usage: bash scripts/03_extract_arrays.sh   (light, run on head node)
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
O=$W/arrays; mkdir -p $O
: > $O/arrays.fa
: > $O/arrays.diploid_coords.bed
tail -n +2 $ARRAYS_TSV | while IFS=$'\t' read id hap chr s e len cov frac; do
  fa=$([[ $hap == hap1 ]] && echo $HAP1 || echo $HAP2)
  $SAMTOOLS faidx $fa ${chr}:$((s+1))-$e | sed "1s/.*/>$id/" >> $O/arrays.fa
  # diploid BAM contig naming: chrN_Hap1 / chrN_Hap2
  H=$([[ $hap == hap1 ]] && echo Hap1 || echo Hap2)
  printf "%s_%s\t%s\t%s\t%s\n" $chr $H $s $e $id >> $O/arrays.diploid_coords.bed
done
$SAMTOOLS faidx $O/arrays.fa
$MINIMAP2 -t 8 -c -x asm20 --secondary=no -Y $UNIT_FA $O/arrays.fa > $O/arrays_vs_unit.paf 2> $O/arrays_vs_unit.log
cut -f1,2 $O/arrays.fa.fai
wc -l $O/arrays_vs_unit.paf
