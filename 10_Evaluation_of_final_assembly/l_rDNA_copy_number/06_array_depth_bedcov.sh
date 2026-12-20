#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 8
#$ -j y
# Read depth across assembled rDNA arrays (+/-300 kb flank, 5 kb windows), whole-array mean depth, and a genome
# baseline (3,000 random 10 kb autosomal windows, both haplotypes) from the existing secphase-corrected diploid
# primary BAMs (read-only). samtools bedcov = summed per-base depth (MAPQ>=0; and MAPQ>=1 as a second pass).
# usage: qsub -N rdna_dp_hifi -o logs/06_depth.hifi.log scripts/06_array_depth_bedcov.sh hifi
#        qsub -N rdna_dp_ont  -o logs/06_depth.ont.log  scripts/06_array_depth_bedcov.sh ont
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
T=$1; BAM=$([[ $T == hifi ]] && echo $HIFI_BAM || echo $ONT_BAM)
O=$W/depth; mkdir -p $O
FAI=$DIPLOID.fai
echo "start $(date) host=$(hostname) $T $BAM"
if [[ ! -s $O/windows.bed ]]; then
  # array windows with flank
  awk -v OFS='\t' 'NR==FNR{L[$1]=$2; next}{s=$2-300000; if(s<0)s=0; e=$3+300000; if(e>L[$1])e=L[$1];
     for(x=s; x<e; x+=5000){y=x+5000; if(y>e)y=e; print $1,x,y,$4}}' $FAI $W/arrays/arrays.diploid_coords.bed > $O/windows.bed
  # random autosomal 10 kb windows (seeded)
  awk '$1~/_Hap[12]$/{print $1"\t"$2}' $FAI > $O/autosomes.genome
  $PY -I -c "
import random; r=random.Random(7); g=[l.split() for l in open('$O/autosomes.genome')]; g=[(a,int(b)) for a,b in g]
tot=sum(b for a,b in g); out=open('$O/random_windows.bed','w')
for i in range(3000):
    x=r.randrange(tot)
    for a,b in g:
        if x<b-10000: out.write(f'{a}\t{x}\t{x+10000}\trand{i}\n'); break
        x-=b
"
fi
for Q in 0 1; do
  for B in windows random_windows; do
    split -n l/8 -d $O/$B.bed $O/$T.$B.q$Q.part.
    for p in $O/$T.$B.q$Q.part.*; do
      $SAMTOOLS bedcov -Q $Q -c $p $BAM > $p.cov &
    done; wait
    cat $O/$T.$B.q$Q.part.*.cov > $O/$T.$B.q$Q.bedcov.tsv; rm -f $O/$T.$B.q$Q.part.*
  done
  $SAMTOOLS bedcov -Q $Q -c $W/arrays/arrays.diploid_coords.bed $BAM > $O/$T.arrays.q$Q.bedcov.tsv
done
echo "done $(date)"
