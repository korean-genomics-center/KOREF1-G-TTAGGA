#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 8
#$ -j y
# PAN027-style (Cechova et al. 2025) marker k-mers for strict read tiling of the rDNA arrays:
# all canonical 31-mers of each array +/-100 kb flank, counted in hap1+hap2 (assembly copy number) and in the
# recruited HiFi rDNA reads (read copy number; all rDNA-containing HiFi reads were recruited, so this equals the
# whole-dataset count for array-internal k-mers). Marker selection is done in 17_tiling.py.
# usage: qsub -N rdna_markers -o logs/16_markers.log scripts/16_build_markers.sh
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
JF=$KMER_ENV/bin/jellyfish; T=${NSLOTS:-8}
O=$W/tiling; mkdir -p $O
echo "start $(date)"
: > $O/regions.fa
tail -n +2 $ARRAYS_TSV | while IFS=$'\t' read id hap chr s e len cov frac; do
  fa=$([[ $hap == hap1 ]] && echo $HAP1 || echo $HAP2)
  a=$((s-100000)); b=$((e+100000))
  $SAMTOOLS faidx $fa ${chr}:$((a+1))-$b | sed "1s/.*/>$id/" >> $O/regions.fa
done
cnt() { local n=$1; shift; $JF count -m 31 -C -s 20M -t $T --if $O/regions.fa -o $O/$n.jf "$@"; $JF dump -c -t $O/$n.jf > $O/$n.counts.tsv; rm -f $O/$n.jf; }
cnt asm_hap1 $HAP1
cnt asm_hap2 $HAP2
echo "zcat $W/recruit/hifi.rdna_reads.fa.gz" > $O/hifi.gen
$JF count -m 31 -C -s 20M -t $T --if $O/regions.fa -g $O/hifi.gen -G 1 -o $O/hifi_rdna_reads.jf
$JF dump -c -t $O/hifi_rdna_reads.jf > $O/hifi_rdna_reads.counts.tsv; rm -f $O/hifi_rdna_reads.jf
gcc -O3 -o $O/kplace $D/scripts/kplace.c
echo "done $(date)"
