#!/bin/bash
# HiFi and ONT depth (primary alignments, any MAPQ) over the outermost 6 kb of all 92 chromosome ends; baseline = median of the
# 3,000 random autosomal 10-kb windows of analysis 30 (MAPQ>=0)
exec </dev/null
O=$(cd "$(dirname "$0")/.." && pwd); A=$O/..
source $A/21_rDNA_CopyNumber/config/env.sh
cd $O/work; mkdir -p dep; awk -v OFS='\t' '$2==0{print $1,0,6000} $2>0{print $1,$3-6000,$3}' ends20k.bed > ends6k.bed
export SAMTOOLS HIFI_BAM ONT_BAM
for T in hifi ont; do B=$([ $T = hifi ] && echo $HIFI_BAM || echo $ONT_BAM)
 awk -v t=$T -v b=$B '{print t,b,$1":"$2+1"-"$3}' ends6k.bed; done | xargs -P 24 -L 1 bash -c '$SAMTOOLS depth -a -G 0x904 -r $2 $1 > dep/$0.$2.txt'
for T in hifi ont; do cat dep/$T.*.txt > $T.ends6k.depth; wc -l $T.ends6k.depth
 awk '{print $4/($3-$2)}' $A/30_Fig_AcroLowConfidence/work/$T.random10k.q0.tsv | sort -g | awk '{a[NR]=$1}END{print a[int((NR+1)/2)]}' > $T.baseline; cat $T.baseline; done
