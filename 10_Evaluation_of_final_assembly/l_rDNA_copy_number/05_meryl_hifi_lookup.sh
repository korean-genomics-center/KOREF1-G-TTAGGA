#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 8
#$ -j y
# HiFi k=31 counts of the target k-mers, from the existing child HiFi meryl DB (read-only; intersect streams the DB).
# usage: qsub -N rdna_meryl_hifi -o logs/05_meryl_hifi.log scripts/05_meryl_hifi_lookup.sh
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
export PATH=$MERQURY_ENV/bin:$PATH
O=$W/kmer
echo "start $(date) host=$(hostname)"
rm -rf $O/targets.k31.meryl
meryl count k=31 threads=${NSLOTS:-8} memory=8 $O/targets_all.fa output $O/targets.k31.meryl
# value of 'intersect' = value of the FIRST input (HiFi read count)
meryl print [ intersect threads=${NSLOTS:-8} $HIFI_K31 $O/targets.k31.meryl ] > $O/hifi.counts.tsv
rm -rf $O/targets.k31.meryl
wc -l $O/hifi.counts.tsv
echo "done $(date)"
