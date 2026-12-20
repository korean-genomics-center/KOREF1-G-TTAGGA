#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 24
#$ -j y
# Targeted re-check: align the recruited raw ONT rDNA reads (all lengths >= 10 kb) to the whole diploid assembly
# (both haplotypes, so flank anchors compete across all 10 acrocentric copies), PAF only.
# usage: qsub -N rdna_ont_dip -o logs/10_ont_vs_diploid.log scripts/10_ont_rdna_reads_vs_diploid.sh
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
O=$W/ontanchor; mkdir -p $O
echo "start $(date) host=$(hostname)"
$MINIMAP2 -t ${NSLOTS:-24} -x lr:hq -c --secondary=no -I 8G $DIPLOID $W/recruit/ont.rdna_reads.fa.gz > $O/ont_rdna_reads_vs_diploid.paf
wc -l $O/ont_rdna_reads_vs_diploid.paf
echo "done $(date)"
