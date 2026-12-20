#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Merqury trio evaluation of the FINAL assembly (hap1=paternal, hap2=maternal) with a given hap-mer set.
# Runs the trio block of merqury.sh: hap_blob.sh, spectra-hap.sh (hap-mer completeness), phase_block.sh x2, block_n_stats.sh
# Usage: 04_trio_eval.sh <outdir> <mat.hapmer.meryl> <pat.hapmer.meryl> <prefix> <k> <child.meryl>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
out=$1; MATH=$2; PATH_H=$3; prefix=$4; k=$5; CHILD=$6
mkdir -p $out/logs; cd $out
echo "start $(date) host=$(hostname) mat=$MATH pat=$PATH_H k=$k child=$CHILD" | tee run.params
ln -sfn $ASM1 .; ln -sfn $ASM2 .
a1=$(basename $ASM1 .fasta); a2=$(basename $ASM2 .fasta)
if [ $k = 21 ]; then   # reuse assembly k21 DBs of the original evaluation (read-only symlinks)
  ln -sfn $OLD_EVAL/$a1.meryl $a1.meryl; ln -sfn $OLD_EVAL/$a2.meryl $a2.meryl
else
  [ -s $D/work/asm_k$k/$a1.meryl/merylIndex ] || { mkdir -p $D/work/asm_k$k; meryl count k=$k threads=$NSLOTS output $D/work/asm_k$k/$a1.meryl $ASM1; }
  [ -s $D/work/asm_k$k/$a2.meryl/merylIndex ] || meryl count k=$k threads=$NSLOTS output $D/work/asm_k$k/$a2.meryl $ASM2
  ln -sfn $D/work/asm_k$k/$a1.meryl $a1.meryl; ln -sfn $D/work/asm_k$k/$a2.meryl $a2.meryl
fi
ln -sfn $MATH maternal.hapmer.meryl; ln -sfn $PATH_H paternal.hapmer.meryl
ln -sfn $CHILD child.k$k.meryl
mat=maternal.hapmer.meryl; pat=paternal.hapmer.meryl
[ -s $prefix.hapmers.count ] || $MERQURY/trio/hap_blob.sh $mat $pat $a1.fasta $a2.fasta $prefix &> logs/$prefix.blob.log
[ -s $prefix.completeness.stats ] || $MERQURY/trio/spectra-hap.sh child.k$k.meryl $mat $pat $a1.fasta $a2.fasta $prefix &> logs/$prefix.spectra-hap.log
$MERQURY/trio/phase_block.sh $a1.fasta $mat $pat $prefix.$a1 &> logs/$prefix.phase-block1.log
$MERQURY/trio/phase_block.sh $a2.fasta $mat $pat $prefix.$a2 &> logs/$prefix.phase-block2.log
$MERQURY/trio/block_n_stats.sh $a1.fasta $prefix.$a1.*.phased_block.bed $a2.fasta $prefix.$a2.*.phased_block.bed $prefix &> logs/$prefix.block_N.log || true
# large intermediates (re-creatable): compress
for f in $prefix.*.sort.bed $prefix.*.switch.bed; do [ -s $f ] && gzip -f -1 $f; done
echo "end $(date)"
