import pysam,numpy as np,collections,re
A="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
F="/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
T={31:{"hap1":2914486222,"hap2":3029134279},21:{"hap1":2914486452,"hap2":3029134509}}
for k in(31,21):
  for h in("hap1","hap2"):
    fa=pysam.FastaFile(F%h); L=dict(zip(fa.references,fa.lengths)); cl=[]
    for l in open(f"{A}/28_QV_RawReads_k21_k31/work/qv/k{k}/final_merqury/hybrid_gt1/final.{h}_only.bed"):
        c,s,e=l.split()[:3]; s=int(s);e=int(e)
        if cl and cl[-1][0]==c and s<=cl[-1][2]: cl[-1][2]=e; cl[-1][3]+=1
        else: cl.append([c,s,e,1])
    K=collections.Counter();C=collections.Counter();ex={};tops=[]
    for c,s,e,n in cl:
        q=fa.fetch(c,max(0,s-100),min(L[c],e+100)).upper();N=len(q);gc=(q.count("G")+q.count("C"))/N;ga=max(q.count("G")+q.count("A"),q.count("C")+q.count("T"))/N
        d=min(s,L[c]-e); tel=(q.count("TTAGGG")+q.count("CCCTAA"))*6/N
        t="1 telomere repeat (>=30% motif)" if tel>=.3 else "2 other, within 15 kb of end" if d<15000 else "3 interior GC>=65" if gc>=.65 else "4 interior GA/CT>=80" if ga>=.8 else "5 interior GC<30" if gc<.3 else "6 interior other"
        K[t]+=n;C[t]+=1; tops.append((n,c,s,e,L[c],round(gc,2),t[:1]))
    tot=sum(K.values()); E=lambda n:-10*np.log10(1-(1-n/T[k][h])**(1/k))
    print(k,h,"kmers",tot,"clusters",len(cl),"QV %.2f"%E(tot))
    for t in sorted(K): print(f"   {t:34s} k-mers {K[t]:6d} {100*K[t]/tot:5.1f}%  clusters {C[t]:4d}  QV without them {E(tot-K[t]):.2f}")
    print("   top",sorted(tops)[-5:][::-1])
    if k==31: print("   first 60bp chr1:",fa.fetch("chr1",0,60))
