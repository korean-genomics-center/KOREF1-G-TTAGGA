#!/bin/bash
# EXPLORATORY (superseded by compute_gene_context.py): used to find which interval set reproduces 99.975/99.989
# usage: feature_overlap.sh <label> <hap1.bed> <hap2.bed>   (BED in per-haplotype chrom names)
# Reports, for CDS / cCRE / gene_body / exon class BEDs (FeatureStratifiedIntegrity), bp and element
# overlap with the merged interval set, per hap and both.
set -euo pipefail
BT=/path/to/KOREF/Resources/Tools/bedtools
CLS=/path/to/KOREF/Results/KOREF_Genomics/Assembly_QC/FeatureStratifiedIntegrity/work
L=$1; shift
TMP=$(mktemp -d)
for h in 1 2; do eval B=\$$h; grep -v '^#' $B | cut -f1-3 | sort -k1,1 -k2,2n | $BT merge -i - > $TMP/e$h.bed; done
for f in CDS cCRE gene_body exon; do
  T=0; I=0; NE=0; NH=0
  for h in 1 2; do
    sort -k1,1 -k2,2n $CLS/hap$h/classes/$f.bed | $BT merge -i - > $TMP/f.bed
    t=$(awk '{s+=$3-$2}END{print s+0}' $TMP/f.bed)
    i=$($BT intersect -a $TMP/f.bed -b $TMP/e$h.bed | awk '{s+=$3-$2}END{print s+0}')
    ne=$(wc -l < $CLS/hap$h/classes/$f.bed); nh=$($BT intersect -u -a $CLS/hap$h/classes/$f.bed -b $TMP/e$h.bed | wc -l)
    printf "%s\t%s\thap%s\t%s\t%s\t%.4f\t%s\t%s\t%.4f\n" $L $f $h $t $i $(awk -v a=$i -v b=$t 'BEGIN{print 100*(1-a/b)}') $ne $nh $(awk -v a=$nh -v b=$ne 'BEGIN{print 100*(1-a/b)}')
    T=$((T+t)); I=$((I+i)); NE=$((NE+ne)); NH=$((NH+nh))
  done
  printf "%s\t%s\tboth\t%s\t%s\t%.4f\t%s\t%s\t%.4f\n" $L $f $T $I $(awk -v a=$I -v b=$T 'BEGIN{print 100*(1-a/b)}') $NE $NH $(awk -v a=$NH -v b=$NE 'BEGIN{print 100*(1-a/b)}')
done
rm -rf $TMP
