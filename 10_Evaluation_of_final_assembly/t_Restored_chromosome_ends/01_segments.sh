#!/bin/bash
# Restored ends of paternal chr13p and maternal chr15q: contigs used, read composition, hap-mers, position in the final assembly, overlap with the draft
exec </dev/null
R=/path/to/KOREF; X=$R/20_Projects/P1_TTAGGA_Resource/analyses/43_LocalAssembly_chr13p_chr15q
source $R/20_Projects/P1_TTAGGA_Resource/analyses/21_rDNA_CopyNumber/config/env.sh
L=$R/Results/KOREF_Assembly/Initial_Assembly/Hifiasm/Local_Assembly/HiFi; Q=$R/Results/KOREF_Assembly/Initial_Assembly/Flye/Align.Winnowmap2/Region_filtered
HM=$R/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/work/hapmers/NEW_k21_HiFi_par3
G13=$(ls $L/Hap1/*with_0.l0/*.bp.p_ctg.gfa); G15=$(ls $L/Hap2/*with_0.l0/*.bp.p_ctg.gfa); cd $X/work
export G13 G15 Q X
$PY - <<'P'
import os,glob,re
X=os.environ["X"]; Q=os.environ["Q"]
rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA"))
use={"13p":[("ptg000021l","+",1,466869),("ptg000001l","+",12646,1284701),("ptg000049l","-",925,864712),("ptg000063l","-",331,129544),("ptg000081l","+",16854,24904),("ptg000068c","+",8660,44980)],
     "15q":[("ptg000001l","-",1,95776)]}
out=open("segments.fa","w"); full=open("contigs_used.fa","w"); comp=open("read_composition.tsv","w"); comp.write("end\tcontig\tcontig_len\treads\tparental\tunclassified\tother\tparental_bp\tunclassified_bp\n")
for end,g,pb,reg in (("13p",os.environ["G13"],"p","chr13_1_5000000"),("15q",os.environ["G15"],"m","chr15_94775221")):
    h="hap2" if end=="13p" else "hap1"
    ids={b:set(open(glob.glob(f"{Q}/*Ref.KOREF_DraftASM.{h}.QRY.PacBio_HiFi*triobin_{b}.{reg}.readid.txt")[0]).read().split()) for b in (pb,"0")}
    seq={}; A={}
    for l in open(g):
        f=l.rstrip("\n").split("\t")
        if f[0]=="S": seq[f[1]]=f[2]
        elif f[0]=="A": A.setdefault(f[1],[]).append((f[4],int(f[6])-int(f[5])))
    tot=[0,0]
    for c in {u[0]:1 for u in use[end]}:
        n=[0,0,0]; b=[0,0]
        for r,l in A[c]:
            k=0 if r in ids[pb] else 1 if r in ids["0"] else 2; n[k]+=1
            if k<2: b[k]+=l
        comp.write(f"{end}\t{c}\t{len(seq[c])}\t{len(A[c])}\t{n[0]}\t{n[1]}\t{n[2]}\t{b[0]}\t{b[1]}\n"); full.write(f">{end}|{c}\n{seq[c]}\n")
    for i,(c,s,a,b) in enumerate(use[end],1):
        x=seq[c][a-1:b].upper(); x=rc(x) if s=="-" else x; out.write(f">{end}|{i}|{c}:{a}-{b}{s}\n{x}\n")
P
cat read_composition.tsv; $SAMTOOLS faidx segments.fa; cut -f1,2 segments.fa.fai
for t in segments contigs_used; do for h in pat mat; do $MERQURY_ENV/bin/meryl-lookup -existence -sequence $t.fa -mers $HM/$h.hapmer.meryl 2>/dev/null | awk -v h=$h -v t=$t '{print t,h,$0}'; done; done
# segments and draft flank on final ends
$PY - <<'P'
d="".join(l.strip() for l in open("draft.chr15.fa") if l[0]!=">").upper()
open("draft15_tail.fa","w").write(">draft_chr15mat_96497654-97497653\n"+d[96497653:97497653]+"\n")
P
$SAMTOOLS faidx $DIPLOID chr13_Hap1:1-3200000 > f13.fa
P='{d=0;for(i=13;i<=NF;i++)if($i~/^NM:i:/)d=substr($i,6); print $1,$2,$3,$4,$5,$6,$8,$9,$10,$11,d}'
echo "## draft tail and 15q segment on final"; cat draft15_tail.fa segments.fa > q15.fa; $MINIMAP2 -x asm5 -c --secondary=no -t 16 end15.fa <(awk '/^>/{on=/15q|draft/} on' q15.fa) 2>/dev/null | awk "$P"
echo "## draft tail vs local contig"; $MINIMAP2 -x asm5 -c --secondary=no -t 16 <(awk '/^>/{on=/15q/} on' contigs_used.fa) draft15_tail.fa 2>/dev/null | awk "$P"
echo "## 13p segments on final"; timeout 900 $MINIMAP2 -x asm5 -c --secondary=no -t 48 f13.fa <(awk '/^>/{on=/13p/} on' segments.fa) 2>/dev/null | awk "$P" | awk '$9>3000'
