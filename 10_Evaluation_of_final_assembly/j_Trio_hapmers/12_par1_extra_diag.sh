#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Why do low-parental-count hap-mers (par1 minus auto set, k21) lower completeness / raise off-parent counts?
# For maternal and paternal 'extra' hap-mers: split by presence in hap1/hap2 assembly; child HiFi count and
# own-parent count histograms. A truly parent-specific 1n k-mer should be at child ~44x and in only its own haplotype;
# shared k-mers mis-labelled because of parental coverage dropout are expected at child ~88x (2n) and in both haplotypes.
# Usage: qsub -pe smp 8 12_par1_extra_diag.sh
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}; H=$D/work/hapmers; W=$D/work/diag_par1_extra_k21; mkdir -p $W; cd $W
A1=$OLD_EVAL/$(basename $ASM1 .fasta).meryl; A2=$OLD_EVAL/$(basename $ASM2 .fasta).meryl
nk() { meryl statistics $1 | awk 'NR==3{print $2}'; }
o=extra_counts.tsv; : > $o
for s in mat pat; do
  par=$D/work/meryl/parents/$([ $s = pat ] && echo pat_KOREF-S1P || echo mat_KOREF-S1M).k21.meryl
  [ -s $s.extra.meryl/merylIndex ] || meryl difference threads=$T output $s.extra.meryl $H/NEW_k21_HiFi_par1/$s.hapmer.meryl $H/NEW_k21_HiFi_auto/$s.hapmer.meryl
  echo -e "$s\textra_total\t$(nk $s.extra.meryl)" >> $o
  meryl intersect threads=$T output $s.extra.in1.meryl $s.extra.meryl $A1
  meryl intersect threads=$T output $s.extra.in2.meryl $s.extra.meryl $A2
  meryl intersect threads=$T output $s.extra.inboth.meryl $s.extra.in1.meryl $A2
  for x in in1 in2 inboth; do echo -e "$s\textra_$x\t$(nk $s.extra.$x.meryl)" >> $o; done
  # wrong haplotype only: mat extra in hap1 not hap2 ; pat extra in hap2 not hap1
  if [ $s = mat ]; then meryl difference threads=$T output $s.extra.wrong.meryl $s.extra.in1.meryl $A2; meryl difference threads=$T output $s.extra.right.meryl $s.extra.in2.meryl $A1
  else meryl difference threads=$T output $s.extra.wrong.meryl $s.extra.in2.meryl $A1; meryl difference threads=$T output $s.extra.right.meryl $s.extra.in1.meryl $A2; fi
  for x in wrong right inboth; do
    echo -e "$s\textra_${x}_only\t$(nk $s.extra.$x.meryl)" >> $o
    meryl histogram $s.extra.$x.meryl > $s.extra.$x.childcnt.hist                                 # hapmer DB holds child counts
    meryl intersect threads=$T output tmp.meryl $par $s.extra.$x.meryl; meryl histogram tmp.meryl > $s.extra.$x.parcnt.hist; rm -rf tmp.meryl
  done
  rm -rf $s.extra.in1.meryl $s.extra.in2.meryl
done
cat $o; echo end $(date)
