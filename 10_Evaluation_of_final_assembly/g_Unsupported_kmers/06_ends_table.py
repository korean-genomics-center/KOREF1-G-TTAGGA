import pysam,collections,glob,sys,math
P="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
F="/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
T={31:{"hap1":2914486222,"hap2":3029134279},21:{"hap1":2914486452,"hap2":3029134509}}
out=open(P+"/39_QV_Unsupported_Kmer_Location/results/terminal_tails_k31.tsv","w"); print("haplotype","chrom","end","unsupported_31mers_within_3kb","innermost_unsupported_bp_from_end","overlap_known_issues_v3_bp",sep="\t",file=out)
tot=0;n=0;big=0;ov=0
for h in("hap1","hap2"):
    fa=pysam.FastaFile(F%h); L=dict(zip(fa.references,fa.lengths))
    ki=[f for f in glob.glob(P+"/*/**/known_issues_v3*"+h+"*.bed",recursive=True)]; KI=[l.split("\t")[:3] for l in open(ki[0]) if l.startswith("chr")] if ki else []
    if h=="hap1": print("KI",ki[:2])
    R=collections.defaultdict(list)
    for l in open(f"{P}/28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.{h}_only.bed"):
        c,s,e=l.split()[:3];s=int(s);e=int(e)
        if s<3000:R[c,"start"].append(e)
        elif L[c]-e<3000:R[c,"end"].append(L[c]-s)
    for (c,w),v in sorted(R.items()):
        m=max(v); a,b=(0,m) if w=="start" else (L[c]-m,L[c]); o=sum(max(0,min(b,int(y))-max(a,int(x))) for d,x,y in KI if d==c)
        print(h,c,w,len(v),m,o,sep="\t",file=out); n+=1; tot+=m; big+=len(v)>=100; ov+=o>0
print("ends",n,"with>=100",big,"total bp",tot,"ends overlapping KI v3",ov)
for k in T:
    for h in T[k]:
        fa=pysam.FastaFile(F%h); L=dict(zip(fa.references,fa.lengths)); D=[min(int(l.split()[1]),L[l.split()[0]]-int(l.split()[2])) for l in open(f"{P}/28_QV_RawReads_k21_k31/work/qv/k{k}/final_merqury/hybrid_gt1/final.{h}_only.bed")]
        E=lambda x:-10*math.log10(1-(1-x/T[k][h])**(1/k)); a=len(D);b=sum(d<3000 for d in D)
        print(k,h,"all",a,"%.2f"%E(a),"| within 3kb",b,"%.1f%%"%(100*b/a),"QV without ends %.2f"%E(a-b),"| QV if every interior k-mer were supported %.2f"%E(b))
