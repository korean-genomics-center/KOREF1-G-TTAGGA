#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 4
#$ -j y
#$ -N chr15q_end
#$ -o logs/04_chr15q_end.log
# read support and trio hap-mers of the restored maternal chr15q end (draft cut 94,775,221 -> final end 96,710,948)
# and, for comparison, the same-size terminal segment of paternal chr15q.
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
A=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/30_Fig_AcroLowConfidence
O=$A/work/chr15q; mkdir -p $O; cd $O
HM=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/work/hapmers/NEW_k21_HiFi_par3
printf 'chr15_Hap2\t94700000\t96710948\nchr15_Hap1\t94008120\t96019068\n' > ends.bed
awk -v OFS='\t' '{for(x=$2;x<$3;x+=50000){e=x+50000; if(e>$3)e=$3; print $1,x,e}}' ends.bed > win50k.bed
for T in hifi ont; do BAM=$([[ $T == hifi ]] && echo $HIFI_BAM || echo $ONT_BAM)
  for Q in 0 20; do $SAMTOOLS bedcov -Q $Q win50k.bed $BAM > $T.q$Q.tsv; done; done
$SAMTOOLS faidx $DIPLOID -r <(awk '{print $1":"$2+1"-"$3}' ends.bed) > ends.fa
for h in pat mat; do $MERQURY_ENV/bin/meryl-lookup -bed -sequence ends.fa -mers $HM/$h.hapmer.meryl -output $h.bed; done
echo DONE > DONE
