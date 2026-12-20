#!/bin/bash
#$ -N r27_tracks
#$ -q all.q
#$ -pe smp 4
#$ -cwd
#$ -o /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/35_PersonalRef_Showcase/logs/02_extract_tracks.log
#$ -j y
#$ -S /bin/bash
# Haplotype-resolved ATAC (dedup BAMs, per haplotype reference) and ONT duplex 5mCpG (modkit pileup,
# HP-tagged reads on their own haplotype reference) over the two showcase loci. Inputs: haplotype-resolved alignments.
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
A=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/35_PersonalRef_Showcase
P=/path/to/KOREF/20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects
W=$A/work; mkdir -p $W; cd $W
# locus hap chrom start end
cat > windows.tsv <<W
APOBEC3	1	chr22	39180000	39265000
APOBEC3	2	chr22	37415000	37500000
GSTM	1	chr1	109825000	109970000
GSTM	2	chr1	109960000	110085000
W
# ATAC: reads (MAPQ>=30, primary, proper) per 100-bp bin summed over 9 libraries + total mapped for RPM
: > atac_bins.tsv; : > atac_totals.tsv
while read L H C S E; do
  for b in $P/atac/p1-atac-asca-koref-dualref-v1/dedup/hap${H}ref/*.bam; do
    $SAMTOOLS view -q 30 -F 0x904 -f 0x2 $b $C:$S-$E | awk -v L=$L -v H=$H -v s=$(basename $b .bam) '{bin=int(($4-1)/100)*100; n[bin]++} END{for(k in n) print L"\t"H"\t"s"\t"k"\t"n[k]}' >> atac_bins.tsv
  done
done < windows.tsv
for H in 1 2; do for b in $P/atac/p1-atac-asca-koref-dualref-v1/dedup/hap${H}ref/*.bam; do
  echo -e "$H\t$(basename $b .bam)\t$($SAMTOOLS idxstats $b | awk '{s+=$3} END{print s}')" >> atac_totals.tsv; done; done
# ONT 5mCpG: sum Nmod / Nvalid over 11 flowcells (modkit bedMethyl: col4 code, col10 Nvalid, col12 Nmod)
: > meth_cpg.tsv
while read L H C S E; do
  for f in $P/methyl_ont/p1-ont-duplex-dualref-v1/pileup/*/hap${H}ref/$C.hp$H.cpg.bedmethyl; do
    awk -v S=$S -v E=$E -v L=$L -v H=$H '$4=="m" && $2>=S && $2<E {print L"\t"H"\t"$2"\t"$12"\t"$10}' $f >> meth_cpg.tsv
  done
done < windows.tsv
echo DONE $(date)
