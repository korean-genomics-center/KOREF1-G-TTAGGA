"""Flagger error bp per exclusive region class, each base counted once (Sex Chr > rDNA > CNTR > SD > Other Autosomal).
Replaces compute_error_by_region of figure_utils, whose _overlap_bp counts a base once per overlapping annotation interval. Usage: script.py run02|orig"""
import sys,os
os.environ["FLAGGER_RUN"]=sys.argv[1]
sys.path.insert(0,"/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/22_Flagger_SecPhase_KnownIssues/scripts")
import figure_utils_run02 as fu, numpy as np
def arr(df,L):
    d={}
    for c,g in df.groupby("chr"):
        if c not in L: continue
        a=np.zeros(L[c],bool)
        for s,e in zip(g["start"],g["end"]): a[int(s):int(e)]=True
        d[c]=a
    return d
out={}
for h in (1,2):
    L=fu.fasta_lengths_from_fai(fu.hap_path(h,"fai")); z=lambda c:np.zeros(L[c],bool)
    M=[arr(x,L) for x in (fu.load_rdna_bed(fu.PATH_CENSAT[h]),fu.load_bed3(fu.hap_path(h,"centr")),fu.load_bed3(fu.hap_path(h,"sd")))]
    for p in("HiFi","ONT"):
        fb=fu.load_flagger_bed(fu.PATH_FLAGGER_BED[p][h],hap=h)
        for lab in("Err","Dup","Col"):
            E=arr(fb[fb["label"]==lab],L)
            for c,e in E.items():
                def add(k,v): out[(p,lab,k)]=out.get((p,lab,k),0)+int(v)
                if c in("chrX","chrY"): add("sex",e.sum()); continue
                r,cn,sd=[m.get(c,z(c)) for m in M]
                add("rdna",(e&r).sum());add("cntr",(e&cn&~r).sum());add("sd",(e&sd&~cn&~r).sum());add("other_auto",(e&~sd&~cn&~r).sum())
for p in("HiFi","ONT"):
    print(sys.argv[1],p,"total",sum(v for k,v in out.items() if k[0]==p)/1e6)
    for k in("cntr","sd","rdna","sex","other_auto"): print("  ",k,[round(out.get((p,l,k),0)/1e6,3) for l in("Err","Dup","Col")],"sum",round(sum(out.get((p,l,k),0) for l in("Err","Dup","Col"))/1e6,2))

from pathlib import Path
o=Path(__file__).resolve().parents[1]/"results/tables"/f"flagger_error_by_region.{sys.argv[1]}.tsv"
with open(o,"w") as f:
    print("platform","label","region","bp",sep="\t",file=f)
    for p in("HiFi","ONT"):
        for l in("Err","Dup","Col"):
            for k in("cntr","sd","rdna","sex","other_auto"): print(p,l,k,out.get((p,l,k),0),sep="\t",file=f)
