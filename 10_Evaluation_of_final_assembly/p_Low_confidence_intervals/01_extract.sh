#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 8
#$ -j y
#$ -N fig30_extract
#$ -o logs/01_extract.log
# Data for the acrocentric low-confidence supplementary figure (all 10 acrocentric p-arms):
#  (1) 25 kb window depth MAPQ>=0 / >=20 from the secphase-corrected diploid HiFi/ONT BAMs (analysis 02; same as Flagger)
#  (2) haploid baseline = median depth of 3,000 random 10 kb autosomal windows (as analysis 21 script 13)
#  (3) reads spanning each rDNA array junction and selected interior points (+-10 kb ONT, +-5 kb HiFi), MAPQ>=0/>=20
#  (4) positions of NEW k21 hap-mers (analysis 24, par3) along the p-arms (meryl-lookup -bed)
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
A=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/30_Fig_AcroLowConfidence
O=$A/work; cd $O
HM=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/work/hapmers/NEW_k21_HiFi_par3
# region ends: last array end + 3 Mb
awk -F'\t' 'NR>1{c=$3"_"($2=="hap1"?"Hap1":"Hap2"); if($5>e[c]) e[c]=$5} END{for(c in e) print c"\t0\t"e[c]+3000000}' $ARRAYS_TSV | sort -V > regions.bed
awk -v OFS='\t' '{for(x=0;x<$3;x+=25000) print $1,x,x+25000}' regions.bed > win25k.bed
$SAMTOOLS faidx $DIPLOID 2>/dev/null || true
grep -E '^chr([1-9]|1[0-9]|2[0-2])_Hap[12]\s' $DIPLOID.fai | cut -f1,2 > auto.genome
$PY - <<'P'
import random; random.seed(30)
g=[l.split() for l in open('auto.genome')]; tot=sum(int(x[1]) for x in g)
out=open('random10k.bed','w'); n=0
while n<3000:
    r=random.randrange(tot)
    for c,L in g:
        L=int(L)
        if r<L:
            s=max(0,min(r,L-10000)); out.write(f"{c}\t{s}\t{s+10000}\n"); n+=1; break
        r-=L
P
sort -k1,1V -k2,2n random10k.bed -o random10k.bed
for T in hifi ont; do
  BAM=$([[ $T == hifi ]] && echo $HIFI_BAM || echo $ONT_BAM)
  for Q in 0 20; do
    $SAMTOOLS bedcov -Q $Q win25k.bed $BAM > $T.win25k.q$Q.tsv &
    $SAMTOOLS bedcov -Q $Q random10k.bed $BAM > $T.random10k.q$Q.tsv &
  done
done
wait
# junction / interior points
awk -F'\t' -v OFS='\t' 'NR>1{c=$3"_"($2=="hap1"?"Hap1":"Hap2"); print c,$4,$1"|DJ"; print c,$5,$1"|PJ"}' $ARRAYS_TSV > points.tsv
printf 'chr13_Hap1\t1940000\tinterior|pat13_distal_1.94\nchr22_Hap1\t4300000\tinterior|pat22_4.30\nchr22_Hap1\t4350000\tinterior|pat22_4.35\nchr22_Hap1\t4445000\tinterior|pat22_4.445\n' >> points.tsv
: > spanning.tsv
while IFS=$'\t' read c p name; do
  for T in hifi ont; do
    BAM=$([[ $T == hifi ]] && echo $HIFI_BAM || echo $ONT_BAM); F=$([[ $T == hifi ]] && echo 5000 || echo 10000)
    for Q in 0 20; do
      n=$($SAMTOOLS view -q $Q -F 0x904 $BAM $c:$((p-F))-$((p+F)) | awk -v p=$p -v f=$F '{c=$6; s=$4; rl=0; while(match(c,/[0-9]+[MDN=X]/)){rl+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if(s<=p-f && s+rl-1>=p+f) n++} END{print n+0}')
      echo -e "$c\t$p\t$name\t$T\tq$Q\t$n" >> spanning.tsv
    done
  done
done < points.tsv
# hap-mer positions on p-arm sequences
$SAMTOOLS faidx $DIPLOID -r <(awk '{print $1":"$2+1"-"$3}' regions.bed) > parms.fa
for h in pat mat; do
  $MERQURY_ENV/bin/meryl-lookup -bed -sequence parms.fa -mers $HM/$h.hapmer.meryl -output $h.hapmers.bed
done
echo DONE > 01.DONE
