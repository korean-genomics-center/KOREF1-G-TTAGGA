#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Sensitivity set: restrict hap-mers to child multiplicity <= 1.5 x child 1n depth (child reads only; no assembly input).
# Mislabelled shared k-mers (parental coverage dropout) sit at child 2n; true heterozygous hap-mers at 1n.
# Usage: qsub -pe smp 8 14_hapmer_1n_subset.sh <src hapmer dir> <dst dir> <max child count>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
src=$1; dst=$2; mx=$3; mkdir -p $dst; cd $dst
echo "src=$src max_child_count=$mx" > run.params
for s in pat mat; do
  [ -s $s.hapmer.meryl/merylIndex ] || meryl less-than $((mx+1)) threads=${NSLOTS:-8} output $s.hapmer.meryl $src/$s.hapmer.meryl
  echo -e "$s.hapmer\t$(meryl statistics $s.hapmer.meryl | awk 'NR==3{print $2}')" >> counts.txt
done
echo end $(date)
