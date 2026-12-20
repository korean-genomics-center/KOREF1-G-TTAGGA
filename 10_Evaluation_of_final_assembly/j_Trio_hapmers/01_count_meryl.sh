#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Usage: qsub -N name -pe smp 8 -v KLIST="21" 01_count_meryl.sh <name> <outdir> <fastq...>
# Counts k=21 and k=31 from RAW reads (no trimming, no N filtering; meryl breaks k-mers at N),
# saves full histogram + statistics, keeps only k-mers with count >= 2 (singletons = sequencing errors).
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
name=$1; shift; outdir=$1; shift
mkdir -p $outdir; cd $outdir
T=${NSLOTS:-16}
echo "start $(date) host=$(hostname) T=$T"; meryl --version 2>&1 | head -1
for k in $KLIST; do
  full=$name.k$k.full.meryl
  final=$name.k$k.meryl
  if [ -s $final/merylIndex ]; then echo "skip $final"; continue; fi
  meryl count k=$k threads=$T memory=100 output $full "$@"
  meryl histogram threads=$T $full > $name.k$k.full.hist
  meryl statistics $full | awk "NR<=12" > $name.k$k.full.stats
  meryl greater-than 1 threads=$T output $final $full
  meryl statistics $final | awk "NR<=12" > $name.k$k.stats
  rm -rf $full
  echo "done k=$k $(date)"
done
echo "end $(date)"
