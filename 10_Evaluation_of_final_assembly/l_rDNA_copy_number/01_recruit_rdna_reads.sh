#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 16
#$ -j y
# Recruit rDNA-containing long reads by aligning ALL reads to the KY962518 45S unit (streaming, hit-only SAM).
# usage: qsub -N rdna_rec_hifi -o logs/01_recruit.hifi.log scripts/01_recruit_rdna_reads.sh hifi
#        qsub -N rdna_rec_ont  -o logs/01_recruit.ont.log  scripts/01_recruit_rdna_reads.sh ont
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
T=$1
case $T in
  hifi) IN=$HIFI_FA; PRESET="map-hifi -Y" ;;
  # map-ont defaults (-m 40 -s 40) recruit ~80% of ONT reads through Alu hits inside the IGS; require >=~3 kb chains
  ont)  IN=$ONT_FQ;   PRESET="map-ont -m 2000 -s 3000" ;;
  *) echo "unknown type $T"; exit 1 ;;
esac
O=$W/recruit; mkdir -p $O
echo "start $(date) host=$(hostname) type=$T in=$IN"; $MINIMAP2 --version
# --secondary=no; hit-only output keeps the stream small
$MINIMAP2 -t ${NSLOTS:-16} -x $PRESET -a --secondary=no --sam-hit-only $UNIT_FA $IN \
  | $SAMTOOLS sort -@4 -m 2G -T $O/$T.tmp -o $O/$T.rdna_hits.vsUnit.bam -
$SAMTOOLS index $O/$T.rdna_hits.vsUnit.bam
# read sequences (primary records carry the full read)
$SAMTOOLS fasta -F 0x904 $O/$T.rdna_hits.vsUnit.bam 2>/dev/null | gzip -1 > $O/$T.rdna_reads.fa.gz
$SAMTOOLS flagstat $O/$T.rdna_hits.vsUnit.bam > $O/$T.rdna_hits.vsUnit.flagstat.txt
echo "done $(date)"
