#!/bin/bash
# Read support of the CYP2D and FCGR3 loci (the CYP2D reads are in Figure 21C): HiFi and ONT primary alignments to the diploid assembly (secphase-corrected, as for the known-issues track).
# depth in 1-kb windows (all primary alignments, and MAPQ >= 20) and the number of reads that span both CYP2D6-like copies of the paternal haplotype (or the extra FCGR3A copy and FCGR3A).
# Output: work/locus_support/<locus>.<platform>.depth.tsv, results/locus_spanning_reads.tsv
exec </dev/null
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); source $A/../21_rDNA_CopyNumber/config/env.sh
O=$A/work/locus_support; mkdir -p $O
# locus  region (window)  span-start span-end (a spanning read covers both)
LOCI="CYP2D_pat chr22_Hap1:42360000-42430000 42374000 42396500
CYP2D_mat chr22_Hap2:40570000-40625000 40583000 40610000
FCGR3_pat chr1_Hap1:159900000-160030000 159921000 160014000"
echo -e "locus\tplatform\tspan_start\tspan_end\treads_all\treads_mapq20" > $A/results/locus_spanning_reads.tsv
while read L R S E; do
  for P in hifi ont; do B=$([ $P = hifi ] && echo $HIFI_BAM || echo $ONT_BAM)
    $SAMTOOLS depth -a -G 0x904 -r $R $B | awk -v OFS='\t' '{w=int($2/1000)*1000; s[w]+=$3; n[w]++} END{for(w in s) print w, s[w]/n[w]}' | sort -k1n > $O/$L.$P.depth.tsv
    $SAMTOOLS depth -a -G 0x904 -Q 20 -r $R $B | awk -v OFS='\t' '{w=int($2/1000)*1000; s[w]+=$3; n[w]++} END{for(w in s) print w, s[w]/n[w]}' | sort -k1n > $O/$L.$P.depth_q20.tsv
    C=${R%%:*}; n1=$($SAMTOOLS view -F 0x904 $B $C:$S-$S | awk -v e=$E '{l=0; c=$6; while (match(c,/[0-9]+[MDN=X]/)) {l+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if ($4<='$S' && $4+l>=e) n++} END{print n+0}')
    n2=$($SAMTOOLS view -F 0x904 -q 20 $B $C:$S-$S | awk -v e=$E '{l=0; c=$6; while (match(c,/[0-9]+[MDN=X]/)) {l+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if ($4<='$S' && $4+l>=e) n++} END{print n+0}')
    echo -e "$L\t$P\t$S\t$E\t$n1\t$n2" >> $A/results/locus_spanning_reads.tsv
  done
done <<< "$LOCI"
cat $A/results/locus_spanning_reads.tsv
