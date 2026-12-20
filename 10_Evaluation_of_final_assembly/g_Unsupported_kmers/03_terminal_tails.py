import pysam,numpy as np,collections
A="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
F="/path/to/KOREF/Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.%s.Reordered.fasta"
T={"hap1":2914486222,"hap2":3029134279}; E=lambda n,h:-10*np.log10(1-(1-n/T[h])**(1/31))
pos={}
for h in T:
    fa=pysam.FastaFile(F%h); L=dict(zip(fa.references,fa.lengths)); B=[l.split()[:3] for l in open(f"{A}/28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.{h}_only.bed")]
    D=np.array([min(int(s),L[c]-int(e)) for c,s,e in B])
    print(h,len(D),{x:(int((D<x).sum()),round(100*(D<x).mean(),1),round(E((D>=x).sum(),h),2)) for x in(500,1000,2000,3000,5000,15000,100000)})
    ends=collections.Counter()
    for (c,s,e),d in zip(B,D):
        if d<15000: ends[(c,"start" if int(s)<15000 else "end")]+=1
    print("  ends with any",len(ends),"of",2*len([c for c in L if L[c]>1e6]),ends.most_common(14))
def show(h,c,s,e):
    q=pysam.FastaFile(F%h).fetch(c,s,e).upper(); print(f"\n{h} {c}:{s}-{e}")
    for i in range(0,len(q),120): print("  ",s+i,q[i:i+120])
show("hap1","chr12",0,2400); show("hap2","chr3",201082700,201084971); show("hap1","chr19",0,1100); show("hap1","chr10",136635700,136636579)
