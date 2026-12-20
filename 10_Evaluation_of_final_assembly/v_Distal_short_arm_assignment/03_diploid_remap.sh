#!/bin/bash
# Usage: 03_diploid_remap.sh [HiC-Pro run folder] [work folder name]; default = 2024 PBMC library. Second run: NovaSeq_20190425_DpnII-HinfI.MapQ0 work2019 (2019 LCL library)
# Remap the Hi-C read pairs that touch an acrocentric short arm to both haplotypes at once (competitive placement).
exec </dev/null
set -o pipefail
R=/path/to/KOREF; A=$R/20_Projects/P1_TTAGGA_Resource/analyses/44_chr13p_chr22p_HiC2024; V=$R/Results/KOREF_Assembly/Assembly_Evaluation/HiC_Evaluation/HiC_Alignment/${1:-NovaSeq_20250113_Arima.MapQ0.4Enz}
DIP=$R/Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta
ST=/path/to/conda/envs/ribotin/bin/samtools; MM=/path/to/conda/envs/ribotin/bin/minimap2; W=$A/${2:-work}; mkdir -p $W; date
for h in 1 2; do
 awk -F'\t' -v AR=$A/results/arrays.$h.tsv 'BEGIN{while((getline l<AR)>0){split(l,x,"\t"); e[x[1]]=x[3]+3000000}}
  ($2 in e)&&($5 in e)&&($3<e[$2]||$6<e[$5])&&!($2==$5&&($6-$3<1000000)&&($3-$6<1000000)){print $1}' $V/Hap$h/results/hic_results/data/sample/sample.allValidPairs > $W/names.$h.txt &
done; wait; [ -s $W/names.1.txt ] && [ -s $W/names.2.txt ] || { echo "no read names"; exit 1; }; sort -u --parallel=32 -S 20G $W/names.1.txt $W/names.2.txt > $W/names.txt; wc -l $W/names*.txt; date
for m in 1 2; do for h in 1 2; do
 $ST view -@ 40 -F 2308 -N $W/names.txt $V/Hap$h/results/bowtie_results/bwt2/sample/*_R$m.*bwt2merged.bam | cut -f1,10 > $W/r$m.h$h.tsv &
done; done; wait; date
for m in 1 2; do cat $W/r$m.h1.tsv $W/r$m.h2.tsv | awk -F'\t' '!s[$1]++{print ">"$1"\n"$2}' > $W/r$m.fa & done; wait; grep -c '>' $W/r1.fa $W/r2.fa
for m in 1 2; do $MM -ax sr -t 64 -I 16g --secondary=no $DIP $W/r$m.fa 2> $W/mm$m.log | awk -F'\t' -v OFS='\t' '!/^@/&&$2<256&&$3!="*"{as=0;nm=-1; for(i=12;i<=NF;i++){if($i~/^NM:i:/)nm=substr($i,6)} print $1,$3,$4,$5,nm,length($10)}' > $W/p$m.tsv & done; wait; wc -l $W/p?.tsv; date; echo REMAP_DONE
