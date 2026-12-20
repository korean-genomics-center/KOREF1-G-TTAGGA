#!/bin/bash
# Is the added 95.8-kb end of maternal 15q maternal? Differences from the paternal end, and which read bins carry each allele
exec </dev/null
R=/path/to/KOREF; X=$R/20_Projects/P1_TTAGGA_Resource/analyses/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh; cd $X/work; mkdir -p hap15; cd hap15
Q=$R/Results/KOREF_Assembly/Initial_Assembly/Flye
$SAMTOOLS faidx $DIPLOID chr15_Hap2:96500001-96710948 | sed '1s/.*/>mat/' > mat.fa; $SAMTOOLS faidx $DIPLOID chr15_Hap1:95700001-96019068 | sed '1s/.*/>pat/' > pat.fa
$MINIMAP2 -x asm5 -c --cs --secondary=no -t 8 pat.fa mat.fa 2>/dev/null > mp.paf; cut -f1-12 mp.paf
export X; $PY - <<'P'
import re
n=0
for l in open("mp.paf"):
    f=l.rstrip().split("\t"); cs=[x for x in f if x.startswith("cs:Z:")][0][5:]; q=int(f[2]); t=int(f[7]); out=[]
    if f[4]=="-": print("minus"); continue
    for op,v in re.findall(r"([:*+\-])([0-9a-z]+)",cs):
        if op==":": q+=int(v); t+=int(v)
        elif op=="*": out.append((q,t,"SNV",v)); q+=1; t+=1
        elif op=="+": out.append((q,t,"INS",len(v))); q+=len(v)
        else: out.append((q,t,"DEL",len(v))); t+=len(v)
    a=[o for o in out if o[0]>=114604]; b=[o for o in out if o[0]<114604]
    print("aln",f[2:9],"| diffs in old part (114.6 kb)",len(b),"SNV",sum(o[2]=="SNV" for o in b),"| in added 95.8 kb",len(a),"SNV",sum(o[2]=="SNV" for o in a))
    print([ (o[0]+96500000,o[2],o[3]) for o in a][:60])
P
# all maternal, paternal and unclassified HiFi reads of the region, aligned competitively to both ends
for b in m p 0; do B=$Q/Align.Winnowmap2/Winnowmap_Align.Ref.KOREF_DraftASM.hap1.QRY.PacBio_HiFi_ccs_converted.Filter_L1000_QV20.triobin_split.triobin_$b.sorted.bam; $SAMTOOLS view -F 0x904 -b $B chr15:95550000 | $SAMTOOLS fastq - 2>/dev/null > $b.fq; done
cat mat.fa pat.fa > both.fa
for b in m p 0; do $MINIMAP2 -ax map-hifi --secondary=no -t 16 both.fa $b.fq 2>/dev/null | $SAMTOOLS sort -o $b.bam - ; $SAMTOOLS index $b.bam
 echo "bin $b reads $(( $(wc -l < $b.fq)/4 ))"; for c in mat:1-114604 mat:114605-210948 pat:120000-222000 pat:222001-319068; do echo "  $c all $($SAMTOOLS view -c -F 0x904 $b.bam $c) MQ>=20 $($SAMTOOLS view -c -q20 -F 0x904 $b.bam $c) perfect(NM<=2,MQ20) $($SAMTOOLS view -q20 -F 0x904 $b.bam $c | awk '{for(i=12;i<=NF;i++)if($i~/^NM:i:/&&substr($i,6)+0<=2)n++}END{print n+0}')"; done; done
