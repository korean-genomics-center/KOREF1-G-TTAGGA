#!/bin/bash
# mean HiFi/ONT depth (primary, any MAPQ) of every interval of the track -> results/interval_depth.tsv
exec </dev/null
O=$(cd "$(dirname "$0")/.." && pwd); A=$O/..; source $A/21_rDNA_CopyNumber/config/env.sh; cd $O/work; mkdir -p dep2; rm -f dep2/*
for h in 1 2; do grep -v '^#' ../../22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/known_issues.hap$h.called_bases.bed | awk -v h=$h -v OFS='\t' '{c=($1=="chrX"||$1=="chrY")?$1:$1"_Hap"h; print c,$2,$3,$4}'
 awk -v h=$h -v OFS='\t' '{c=($1=="chrX"||$1=="chrY")?$1:$1"_Hap"h; print c,$2,$3,$5}' kmer_clusters.hap$h.bed
 awk -F'\t' -v h=$h -v OFS='\t' '$4~/^(low_conf|terminal)/{c=($1=="chrX"||$1=="chrY")?$1:$1"_Hap"h; print c,$2,$3,$7}' ../../39_QV_Unsupported_Kmer_Location/results/known_issues_v4.hap$h.bed; done > iv.bed
export SAMTOOLS HIFI_BAM ONT_BAM; wc -l iv.bed
for T in hifi ont; do B=$([ $T = hifi ] && echo $HIFI_BAM || echo $ONT_BAM); awk -v t=$T -v b=$B '{print t,b,$1":"$2+1"-"$3,$4}' iv.bed; done | xargs -P 24 -L 1 bash -c '$SAMTOOLS depth -a -G 0x904 -r $2 $1 | awk -v t=$0 -v r=$2 -v l=$3 "{s+=\$3;n++; if(m==\"\"||\$3<m)m=\$3}END{print l\"\t\"r\"\t\"t\"\t\"n\"\t\"s/n\"\t\"m}" > dep2/$0.$2.txt'
(printf 'locus_id\tregion\tplatform\tbp\tmean_depth\tmin_depth\n'; cat dep2/*.txt) > ../results/interval_depth.tsv
