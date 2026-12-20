#!/bin/bash
# Hap-mers of the restored ends at every stage from the gap-closed draft to the final assembly; haplotype comparison and reads of the 95.8-kb 15q end
exec </dev/null
R=/path/to/KOREF; X=$R/20_Projects/P1_TTAGGA_Resource/analyses/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
HM=$R/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/work/hapmers/NEW_k21_HiFi_par3; Y=$R/Results/KOREF_Assembly/Polishing/Reference_Fasta
cd $X/work; mkdir -p st; export Y X DIPLOID
$PY - <<'P'
import os
from concurrent.futures import ThreadPoolExecutor
Y=os.environ["Y"]; pre="PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_"
S=[("00_gapclosed","Gapclosed_Fasta/CuratedGapclosedASM.KOREF_S1.Trio_Specific.UpperCase.hap%d.fasta")]
for i in (1,2): S+=[(f"{i}a_R{i}.SV",f"Round{i}.SV_Polished_Fasta/{pre}R{i}.SV.hap%d.fasta"),(f"{i}b_R{i}.SV_SNV",f"Round{i}.SV_SNV_Polished_Fasta/{pre}R{i}.SV_SNV.hap%d.fasta")]
for i in (3,4): S+=[(f"{i}a_R{i}.SV",f"Round{i}.SV_Polished_Fasta/{pre}R{i}.SV.hap%d.fasta"),(f"{i}b_R{i}.SV_SNV",f"Round{i}.SV_SNV_Polished_Fasta/{pre}R{i}.SV_SNV.hap%d.fasta")]
S+=[("4c_R4.Man",f"Round4.Manual_Polished_Fasta/{pre}R4.Man.hap%d.fasta"),("4d_A4R5.Man",f"Manual_Polishing/After_Round4/Round5.Manual_Polished_Fasta/{pre}R5.Man.hap%d.fasta"),("4e_A4R6.Man",f"Manual_Polishing/After_Round4/Round6.Manual_Polished_Fasta/{pre}R6.Man.hap%d.fasta")]
S+=[("9_final",os.environ["DIPLOID"])]
def get(a):
    n,f,h=a; c="chr13" if h==1 else "chr15"
    p=f if f.startswith("/") else f"{Y}/{f%h}"; on=False; b=[]
    if not os.path.exists(p): return n,h,None
    for l in open(p):
        if l[0]==">": 
            if on: break
            t=l[1:].split()[0]; on=(t==c or t==f"{c}_Hap{h}")
        elif on: b.append(l.strip())
    s="".join(b); return n,h,s
with ThreadPoolExecutor(6) as ex: r=list(ex.map(get,[(n,f,h) for n,f in S for h in (1,2)]))
with open("st/stage.fa","w") as o:
    for n,h,s in r:
        if not s: print("missing",n,h); continue
        print(n,"chr13p" if h==1 else "chr15q",len(s)); o.write(f">{n}|{'13p' if h==1 else '15q'}\n{s[:2900000] if h==1 else s[-1100000:]}\n")
P
for h in pat mat; do $MERQURY_ENV/bin/meryl-lookup -bed -sequence st/stage.fa -mers $HM/$h.hapmer.meryl -output st/$h.bed 2>/dev/null; done
$PY - <<'P'
import collections
d=collections.defaultdict(list)
for h in ("pat","mat"):
    for l in open(f"st/{h}.bed"): f=l.split("\t"); d[f[0],h].append(int(f[1]))
for n in sorted({k[0] for k in d}):
    for h in ("pat","mat"):
        v=d[n,h]
        if "13p" in n: b=collections.Counter(x//100000 for x in v if x<2588786); print(n,h,"0-2.59Mb",sum(b.values()),"| 1.9-2.0:",b[19],"2.4-2.5:",b[24],"2.5-2.59:",b[25])
        else: print(n,h,"last 1.02 Mb",sum(x>=78300 for x in v),"last 95.8 kb",sum(x>=1100000-96346 for x in v))
P
# 15q end: maternal vs paternal haplotype, and bins of the reads that build it
$SAMTOOLS faidx $DIPLOID chr15_Hap2:96614605-96710948 > m96.fa; $MINIMAP2 -x asm5 -c --cs --secondary=no -t 8 opp15.fa m96.fa 2>/dev/null | cut -f1-12,13-23 | cut -c1-700
$PY - <<'P'
import glob,os
R="/path/to/KOREF/Results/KOREF_Assembly/Initial_Assembly/"
ids={b:set(open(glob.glob(R+f"Flye/Align.Winnowmap2/Region_filtered/*Ref.KOREF_DraftASM.hap1.QRY.PacBio_HiFi*triobin_{b}.chr15_94775221.readid.txt")[0]).read().split()) for b in "m0"}
n={"m":0,"0":0}; out=[]
for l in open(glob.glob(R+"Hifiasm/Local_Assembly/HiFi/Hap2/*with_0.l0/*.bp.p_ctg.gfa")[0]):
    f=l.split("\t")
    if f[0]=="A" and f[1]=="ptg000001l":
        s=int(f[2]); e=s+int(f[6])-int(f[5]); b="m" if f[4] in ids["m"] else "0"
        out.append((s,e,b))
for a in range(0,200000,10000): print(a,"m",sum(s<a+10000 and e>a and b=="m" for s,e,b in out),"0",sum(s<a+10000 and e>a and b=="0" for s,e,b in out),end=" ; ")
P
