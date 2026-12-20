#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 24
#$ -j y
# ribotin-ref (ribotin 1.5, -x human preset: CHM13 rDNA recruitment reference, KY962518 annotation) on the
# pre-recruited HiFi rDNA reads, optionally + recruited ONT reads (>= 100 kb) for morph (unit-level) resolution.
# The assembly is hifiasm-based, so the reference-guided mode is used.
# usage: qsub -N rdna_ribotin_hifi -o logs/12_ribotin.hifi.log    scripts/12_ribotin_ref.sh hifi
#        qsub -N rdna_ribotin_ont  -o logs/12_ribotin.hifi_ont.log scripts/12_ribotin_ref.sh hifi_ont
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
export PATH=$RIBOTIN_ENV/bin:$PATH
M=$1; O=$W/ribotin; mkdir -p $O
echo "start $(date) host=$(hostname) mode=$M"; ribotin-ref --version
HIFI=$O/hifi.rdna_reads.fa
[[ -s $HIFI ]] || zcat $W/recruit/hifi.rdna_reads.fa.gz > $HIFI
# '-x human' resolves its bundled files relative to the conda base prefix on this system (missing), so the preset
# is spelled out explicitly with the env's bundled files.
PRESET="-r $RIBOTIN_SHARE/chm13_rDNAs.fa --orient-by-reference $UNIT_FA --approx-morphsize 45000 --annotation-reference-fasta $UNIT_FA --annotation-gff3 $UNIT_GFF"
case $M in
  hifi)
    ribotin-ref $PRESET -t ${NSLOTS:-24} --sample-name KOREF1 -i $HIFI -o $O/ref_hifi ;;
  hifi_ont)
    ONT=$O/ont.rdna_reads.ge100kb.fa
    [[ -s $ONT ]] || $KMER_ENV/bin/seqkit seq -m 100000 $W/recruit/ont.rdna_reads.fa.gz > $ONT
    ribotin-ref $PRESET -t ${NSLOTS:-24} --sample-name KOREF1 -i $HIFI --nano $ONT -o $O/ref_hifi_ont ;;
  *) echo "unknown mode"; exit 1 ;;
esac
echo "done $(date)"
