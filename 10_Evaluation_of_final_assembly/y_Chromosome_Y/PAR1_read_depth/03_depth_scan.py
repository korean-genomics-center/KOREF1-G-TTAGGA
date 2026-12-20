# windows where both platforms show about twice the median depth: sequence of the other haplotype (or another copy) that the assembly lacks
import pyBigWig,gzip,numpy as np,glob
Z="/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/"
for h in("HAP1","HAP2"):
    O=pyBigWig.open(glob.glob(Z+f"quality_control/read_depth/*{h}.ONT_depth_mapq10.bw")[0]); H=pyBigWig.open(glob.glob(Z+f"quality_control/read_depth/*{h}.HiFi_depth_mapq10.bw")[0])
    cen={}
    for l in gzip.open(glob.glob(Z+f"annotation/centromeric_satellite/*{h}*censat.bed.gz")[0],"rt"):
        f=l.split("\t"); cen.setdefault(f[0],[]).append((int(f[1]),int(f[2])))
    W=20000; hits=[]
    for c,L in O.chroms().items():
        n=L//W
        o=np.nan_to_num(np.array(O.stats(c,0,n*W,nBins=n,exact=True),float)); i=np.nan_to_num(np.array(H.stats(c,0,n*W,nBins=n,exact=True),float))
        base=np.median(o); bi=np.median(i); k=0
        for lo,up in((1.5,None),):
            m=(o>1.55*base)&(i>1.25*bi)
            j=0
            while j<n:
                if m[j]:
                    e=j
                    while e+1<n and (m[e+1] or (e+2<n and m[e+2])): e+=1
                    if e-j+1>=3:
                        s,t=j*W,(e+1)*W; ov=sum(max(0,min(t,b)-max(s,a)) for a,b in cen.get(c,[]))/(t-s)
                        hits.append((c,s,t,round(o[j:e+1].mean()/base,2),round(i[j:e+1].mean()/bi,2),round(ov,2)))
                    j=e+1
                else: j+=1
    print(h,"windows with ~2x depth >=60 kb:",len(hits)); [print("  ",x) for x in hits]
