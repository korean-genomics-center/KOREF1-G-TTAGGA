#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 16
#$ -j y
# Targeted canonical 31-mer counting (jellyfish --if): only k-mers of the KY962518 unit + single-copy control
# candidates are counted, so the full read set is streamed without building a genome-wide k-mer DB.
# usage: qsub -N rdna_jf_ilmn -o logs/04_jf.illumina.log scripts/04_jellyfish_targeted_count.sh illumina
#        bash scripts/04_jellyfish_targeted_count.sh asm      (hap1, hap2, arrays separately; light)
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
JF=$KMER_ENV/bin/jellyfish
O=$W/kmer; TGT=$O/targets_all.fa
T=${NSLOTS:-16}
echo "start $(date) host=$(hostname) mode=$1"; $JF --version
count() { # name, inputs...
  local name=$1; shift
  $JF count -m 31 -C -s 2M -t $T --if $TGT -o $O/$name.jf "$@"
  $JF dump -c -t $O/$name.jf > $O/$name.counts.tsv
  rm -f $O/$name.jf
}
case $1 in
  illumina)
    : > $O/illumina.generators
    for f in $ILLUMINA_FQ; do echo "pigz -dc -p 3 $f" >> $O/illumina.generators; done
    $JF count -m 31 -C -s 2M -t $T --if $TGT -g $O/illumina.generators -G 4 -o $O/illumina.jf
    $JF dump -c -t $O/illumina.jf > $O/illumina.counts.tsv; rm -f $O/illumina.jf ;;
  asm)
    count asm_hap1 $HAP1
    count asm_hap2 $HAP2
    count asm_arrays $W/arrays/arrays.fa ;;
  *) echo "unknown mode"; exit 1 ;;
esac
echo "done $(date)"
