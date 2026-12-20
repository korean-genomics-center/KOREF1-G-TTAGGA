#!/bin/bash
# Reads over the first 44 bases of PRKRAP1 on the paternal haplotype (chr6:32,562,582-32,562,625): primary alignments with MAPQ >= 20 that cover the whole interval,
# how many of them carry an insertion or deletion against the assembly in it, and how many carry a 2-bp deletion within bases 15-24 (the five other PRKRAP1 copies have one there). Output: results/prkrap1_read_support.tsv
exec </dev/null
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); source "$A/../21_rDNA_CopyNumber/config/env.sh"
echo -e "reads\tcovering\twith_indel_in_interval\twith_2bp_deletion_at_bases_15_24" > $A/results/prkrap1_read_support.tsv
for x in HiFi:$HIFI_BAM ONT:$ONT_BAM; do
  $SAMTOOLS view -F 2308 -q 20 "${x#*:}" chr6_Hap1:32562582-32562625 | awk -v n=${x%%:*} 'BEGIN{FS=OFS="\t"; S=32562582; E=32562625}
   {p=$4; c=$6; bad=0; d2=0; while(match(c,/^[0-9]+[MIDNSHP=X]/)){l=substr(c,1,RLENGTH-1)+0; o=substr(c,RLENGTH,1); c=substr(c,RLENGTH+1);
     if(o=="I" && p>S && p<=E) bad=1; if(o=="D" && l==2 && p>=S+14 && p<=S+23) d2=1; if(o=="D" && p<=E && p+l-1>=S) bad=1; if(o~/[MDN=X]/) p+=l} if($4<=S && p-1>=E){t++; b+=bad; d+=d2}} END{print n,t+0,b+0,d+0}' >> $A/results/prkrap1_read_support.tsv
done
cat $A/results/prkrap1_read_support.tsv
