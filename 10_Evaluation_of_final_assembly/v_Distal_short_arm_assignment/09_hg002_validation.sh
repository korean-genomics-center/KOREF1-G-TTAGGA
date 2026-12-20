#!/bin/bash
# Control for the Hi-C test: the same competitive diploid placement on HG002 (v1.1, GCA_018852605.3 / GCA_018852615.3), whose distal short arms are taken as correctly assigned.
# Hi-C reads: public HPRC_PLUS HG002, HiC_150PE. Usage: 09_hg002_validation.sh LIB (default HG002.HiC_1_S1)
exec </dev/null
set -eo pipefail
L=${1:-HG002.HiC_1_S1}; R=/path/to/KOREF; A=$(cd "$(dirname "$0")/.." && pwd); W=$A/work_hg002; mkdir -p $W/fastq; cd $W
B=/path/to/conda/envs/ribotin/bin; G=$R/Resources/ReferenceGenome/HG002; U=https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC_PLUS/HG002/raw_data/hic
case $L in HG002.HiC_2) F=("$L"_R1.fastq.gz "$L"_R2.fastq.gz);; *) F=("$L"_R1_001.fastq.gz "$L"_R2_001.fastq.gz);; esac
date; for n in 1 2; do curl -sSf "$U/HiC_${n}_notes.txt" -o HiC_${n}_notes.txt; done
P=(); for f in "${F[@]}"; do curl -sSf -C - --retry 20 --retry-delay 20 "$U/HiC_150PE/$f" -o fastq/$f & P+=($!); done
# chromosome names and reference (runs while the reads download)
if [ ! -s dip.fa.fai ]; then
 cat $G/GCA_018852605.3_hg002v1.1.pat_genomic.fna $G/GCA_018852615.3_hg002v1.1.mat_genomic.fna > dip.fa; $B/samtools faidx dip.fa
 for h in pat mat; do grep -h '^>' $G/*v1.1.${h}_genomic.fna | sed -nE "s/^>([^ ]+) .*chromosome ([0-9XY]+).*/\1\t$h chr\2/p"; done > names.tsv
 grep -E 'chr(13|14|15|21|22)$' names.tsv | cut -f1 > acro.txt; [ $(wc -l < acro.txt) = 10 ]
 # rDNA arrays: 1-kb pieces of one KOREF1 45S repeat unit, hits >= 95% identity
 D=$R/Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta
 $B/samtools faidx $D chr21_Hap2:3300001-3345000 | awk '!/^>/{s=s $0}END{for(i=1;i<length(s);i+=1000)print ">u"i"\n"substr(s,i,1000)}' > unit.fa
 $B/samtools faidx dip.fa $(cat acro.txt) > acro.fa
 $B/minimap2 -cx asm10 -t 32 -N 20000 -p 0.3 acro.fa unit.fa 2>/dev/null | awk -F'\t' '$11>=500&&$10/$11>=.95{print $6"\t"$8"\t"$9"\t"$1}' | sort -k1,1 -k2,2n > unit_hits.tsv
fi
for p in "${P[@]}"; do wait $p; done; ls -l fastq; date
for m in 1 2; do $B/minimap2 -ax sr -t 96 -I 16g --secondary=no dip.fa fastq/${F[$((m-1))]} 2> $L.mm$m.log | awk -F'\t' -v OFS='\t' 'BEGIN{while((getline l<"acro.txt")>0)k[l]=1} !/^@/{if($2<256)n++} !/^@/&&$2<256&&($3 in k)&&$5>=20{print $1,$3,$4,$5,0,length($10)} END{print n > "/dev/stderr"}' > $L.p$m.tsv 2> $L.n$m.txt & P2[$m]=$!; done
wait ${P2[1]}; wait ${P2[2]}; wc -l $L.p?.tsv; cat $L.n?.txt; date; echo HG002_DONE
