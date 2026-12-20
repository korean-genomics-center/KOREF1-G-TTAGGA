#!/bin/bash
# Read support of the two restored ends in the final assembly; hap-mers per section; reads across the 15q join
exec </dev/null
R=/path/to/KOREF; A=$R/20_Projects/P1_TTAGGA_Resource/analyses; X=$A/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh; cd $X/work
printf 'chr15_Hap2\t96614605\t96710948\nchr15_Hap2\t95689234\t96614605\nchr13_Hap1\t0\t2588786\nchr13_Hap1\t0\t2791608\n' > sup.bed
for t in HIFI ONT; do b=${t}_BAM; for q in 0 20; do echo "$t MQ>=$q"; $SAMTOOLS bedcov -Q $q sup.bed ${!b} | awk '{printf "  %s:%d-%d mean depth %.1f\n",$1,$2,$3,$4/($3-$2)}'; done; done
for t in hifi ont; do for q in 0 20; do awk -v t=$t -v q=$q '{v[NR]=$4/($3-$2)} END{n=asort(v); print "genome median",t,"MQ>="q,v[int((n+1)/2)]}' $A/30_Fig_AcroLowConfidence/work/$t.random10k.q$q.tsv 2>/dev/null || sort -k4,4n $A/30_Fig_AcroLowConfidence/work/$t.random10k.q$q.tsv | awk -v t=$t -v q=$q '{v[NR]=$4/($3-$2)} END{print "genome median",t,"MQ>="q,v[int((NR+1)/2)]}'; done; done
span(){ $SAMTOOLS view -q $4 -F 0x904 $1 $2:$(($3-$5))-$(($3+$5)) | awk -v p=$3 -v f=$5 '{c=$6;s=$4;rl=0;while(match(c,/[0-9]+[MDN=X]/)){rl+=substr(c,RSTART,RLENGTH-1);c=substr(c,RSTART+RLENGTH)} if(s<=p-f&&s+rl-1>=p+f)n++}END{print n+0}'; }
for j in "chr15_Hap2 96614605 join15q" "chr13_Hap1 466851 join13_1-2" "chr13_Hap1 1738906 join13_2-3" "chr13_Hap1 2603481 join13_3-4" "chr13_Hap1 2731736 join13_4-5" "chr13_Hap1 2776066 join13_6-fill" "chr13_Hap1 2791608 join13_fill-draft"; do set -- $j; echo "$3 $1:$2 ONT(+-10kb) q0 $(span $ONT_BAM $1 $2 0 10000) q20 $(span $ONT_BAM $1 $2 20 10000) | HiFi(+-5kb) q0 $(span $HIFI_BAM $1 $2 0 5000) q20 $(span $HIFI_BAM $1 $2 20 5000)"; done
grep -rnE "#[0-9A-Fa-f]{6}" $R/20_Projects/P1_TTAGGA_Resource/supplementary_tables/scripts/*S17* $A/40_KnownIssues_Landscape/scripts/*.py 2>/dev/null | head -12 | cut -c1-260
