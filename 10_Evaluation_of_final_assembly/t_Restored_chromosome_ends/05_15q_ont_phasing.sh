#!/bin/bash
# ONT reads that link SNVs of the original maternal sequence (proximal to the join) with SNVs of the added 15q end
exec </dev/null
R=/path/to/KOREF; X=$R/20_Projects/P1_TTAGGA_Resource/analyses/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh; cd $X/work/hap15
$SAMTOOLS view -b -F 0x904 $ONT_BAM chr15_Hap2:96500001-96710948 chr15_Hap1:95809000-96019068 | $SAMTOOLS fastq - 2>/dev/null > ont.fq
$SAMTOOLS view -b -F 0x904 $HIFI_BAM chr15_Hap2:96500001-96710948 chr15_Hap1:95809000-96019068 | $SAMTOOLS fastq - 2>/dev/null > hifi.fq
for t in ont hifi; do pre=$([ $t = ont ] && echo lr:hq || echo map-hifi); $MINIMAP2 -ax $pre --secondary=no -t 24 mat.fa $t.fq 2>/dev/null | $SAMTOOLS sort -o link.$t.bam -; $SAMTOOLS index link.$t.bam; done
export SAMTOOLS; $PY - <<'P'
import re,subprocess,os,collections,json
f=open("mp.paf").read().split("\n")[0].split("\t"); cs=[x for x in f if x.startswith("cs:Z:")][0][5:]; q=int(f[2]); snv={}
for op,v in re.findall(r"([:*+\-])([0-9a-z]+)",cs):
    if op==":": q+=int(v)
    elif op=="*": snv[q]=(v[1].upper(),v[0].upper()); q+=1
    elif op=="+": q+=len(v)
J=114604; keys=sorted(snv); old=[k for k in keys if k<J-300]; new=[k for k in keys if 117000<k<202000]
print("SNVs proximal to the join",len(old),old[0]+96500001,old[-1]+96500001,"| in the added end",[(k+96500001,)+snv[k] for k in new])
res={}
for t in ("ont","hifi"):
    calls={}
    for l in subprocess.run([os.environ["SAMTOOLS"],"view","-F","0x904",f"link.{t}.bam"],capture_output=True,text=True).stdout.splitlines():
        c=l.split("\t"); p=int(c[3])-1; i=0; s=c[9]; d={}; W=set(old+new); it=sorted(W); import bisect
        for n,o in re.findall(r"(\d+)([MIDNSHP=X])",c[5]):
            n=int(n)
            if o in "M=X":
                for k in it[bisect.bisect_left(it,p):bisect.bisect_left(it,p+n)]:
                    b=s[i+k-p]; d[k]="m" if b==snv[k][0] else "p" if b==snv[k][1] else "x"
                p+=n; i+=n
            elif o in "IS": i+=n
            elif o in "DN": p+=n
        calls[c[0]]=(d,len(s),int(c[4]))
    grp=collections.defaultdict(collections.Counter); link=collections.Counter(); nb=collections.Counter(); rd=[]
    for r,(d,L,mq) in calls.items():
        o=[d[k] for k in old if k in d]; m,pn=o.count("m"),o.count("p"); h="M" if m>=3 and m>=5*pn else "P" if pn>=3 and pn>=5*m else None
        for k in new:
            if k in d: grp[k][(h or "-")+d[k]]+=1
        if h:
            z=[d[k] for k in new if k in d]
            if z: nb[h]+=1; rd.append((h,m,pn,"".join(d.get(k,".") for k in new),L))
    print("##",t,"reads",len(calls),"| reads phased by >=3 proximal SNVs that also reach the added end",dict(nb))
    for k in new: print("  ",k+96500001,snv[k],dict(grp[k]))
    print("   patterns at",[k+96500001 for k in new],collections.Counter((h,x) for h,_,_,x,_ in rd).most_common(14))
P
