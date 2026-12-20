#!/bin/bash
# Where do the hifiasm contigs of the acrocentric short arms lie in the released assembly? Contigs cut into 20-kb pieces; pieces matching at >= 99.9% identity are chained.
exec </dev/null
R=/path/to/KOREF; I=$R/Results/KOREF_Assembly; A=$R/20_Projects/P1_TTAGGA_Resource/analyses/44_chr13p_chr22p_HiC2024; W=$A/work; T=$W/trace; mkdir -p $T
ST=/path/to/conda/envs/ribotin/bin/samtools; MM=/path/to/conda/envs/ribotin/bin/minimap2; DIP=$I/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta
D=$I/Initial_Assembly/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/KOREF_S1.ul_L100kb_QV15.hifi_L1000_QV20.triobinning.Trio_Specific.asm.dip
for h in 1 2; do F=$D.hap$h.p_ctg.fasta
 n=$([ $h = 1 ] && echo "h1tg000032l h1tg000029l h1tg000037l h1tg000064l h1tg000016l" || echo "h2tg000037l h2tg000021l h2tg000033l h2tg000039l h2tg000045l h2tg000038l h2tg000052l h2tg000030l h2tg000043l h2tg000061l")
 : > $T/r$h.txt; for c in $n; do L=$(awk -v c=$c '$1==c{print $2}' $F.fai); for ((i=1;i+19999<=L;i+=20000)); do echo "$c:$i-$((i+19999))"; done; done >> $T/r$h.txt
 $ST faidx $F -r $T/r$h.txt > $T/q$h.fa; $ST faidx $DIP $(for c in 13 14 15 21 22; do echo chr${c}_Hap$h:1-30000000; done) > $T/t$h.fa; wc -l < $T/r$h.txt
 timeout 240 $MM -cx asm5 -t 48 -N 1 --secondary=no -K 20M $T/t$h.fa $T/q$h.fa 2>/dev/null > $T/ctg$h.paf; echo "rc $?"
done
/path/to/conda/bin/python3 - <<P
import collections
for h in "12":
    b={}
    for l in open("$T/ctg%s.paf"%h):
        f=l.split("\t"); i=int(f[9])/int(f[10])
        if int(f[10])<18000 or i<.999: continue
        c,r=f[0].split(":"); s=int(r.split("-")[0])
        if (c,s) not in b or i>b[c,s][0]: b[c,s]=(i,f[5].split(":")[0],int(f[7]),f[4],int(f[11]))
    tot=collections.Counter(l.split(":")[0] for l in open("$T/r%s.txt"%h))
    for c in tot:
        seg=[]
        for s in range(1,tot[c]*20000,20000):
            v=b.get((c,s))
            if not v: continue
            if seg and seg[-1][0]==v[1] and abs(v[2]-seg[-1][4])<400000 and s-seg[-1][2]<400000: g=seg[-1]; g[2]=s+20000; g[4]=v[2]; g[5]+=1; g[6]=min(g[6],v[2]); g[7]=max(g[7],v[2]+20000)
            else: seg.append([v[1],s,s+20000,0,v[2],1,v[2],v[2]+20000])
        print(c,"%.2f Mb"%(tot[c]*.02),"matched",sum(1 for k in b if k[0]==c),"/",tot[c],"|"," ; ".join(f"{g[1]/1e6:.2f}-{g[2]/1e6:.2f} > {g[0]}:{g[6]/1e6:.2f}-{g[7]/1e6:.2f}" for g in seg if g[5]>=4))
P
