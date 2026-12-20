#!/bin/bash
# At the SNVs between the two assembled 15q ends: alleles in HiFi reads by bin, and allele-specific 21-mers in the parental reads
exec </dev/null
R=/path/to/KOREF; X=$R/20_Projects/P1_TTAGGA_Resource/analyses/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh; cd $X/work/hap15
H=$R/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration; ls -d $H/work/*/*.meryl $H/work/*.meryl 2>/dev/null | head -30
for b in m p 0; do $MINIMAP2 -ax map-hifi --secondary=no -t 16 mat.fa $b.fq 2>/dev/null | $SAMTOOLS sort -o only.$b.bam -; $SAMTOOLS index only.$b.bam; done
S="114898 114975 115052 116546 121134 146695 158842 189940 198797"      # 0-based + 1 below
for p in $S; do q=$((p+1)); echo -n "chr15_Hap2:$((96500000+q)) "; for b in m p 0; do echo -n "$b: $($SAMTOOLS mpileup -x -B -A -q 1 -Q 10 -f mat.fa -r mat:$q-$q only.$b.bam 2>/dev/null | awk '{s=$5; gsub(/\^./,"",s); gsub(/\$/,"",s); while(match(s,/[+-][0-9]+/)){n=substr(s,RSTART+1,RLENGTH-1); s=substr(s,1,RSTART-1) substr(s,RSTART+RLENGTH+n)} m=gsub(/[.,]/,"",s); s=toupper(s); a=gsub(/A/,"",s);c=gsub(/C/,"",s);g=gsub(/G/,"",s);t=gsub(/T/,"",s); printf "mat-allele %d, A%d C%d G%d T%d",m,a,c,g,t}') | "; done; echo; done
export S; $PY - <<'P'
import os,re
L=lambda f:"".join(l.strip() for l in open(f) if l[0]!=">").upper()
m,p=L("mat.fa"),L("pat.fa"); f=open("mp.paf").read().split("\n")[0].split("\t"); cs=[x for x in f if x.startswith("cs:Z:")][0][5:]; q,t=int(f[2]),int(f[7]); pos={}
for op,v in re.findall(r"([:*+\-])([0-9a-z]+)",cs):
    if op==":": q+=int(v); t+=int(v)
    elif op=="*": pos[q]=t; q+=1; t+=1
    elif op=="+": q+=len(v)
    else: t+=len(v)
o=open("alleles.fa","w")
for x in map(int,os.environ["S"].split()):
    if x in pos: o.write(f">mat_{x}\n{m[x-20:x+21]}\n>pat_{x}\n{p[pos[x]-20:pos[x]+21]}\n")
P
