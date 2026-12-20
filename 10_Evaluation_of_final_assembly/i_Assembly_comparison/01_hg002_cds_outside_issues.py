"""Share of HG002 Q100 v1.1 gene and CDS bases outside its published issue list (v4). Run in an empty work directory; downloads public files."""
import urllib.request,gzip,collections,os
U="https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/annotation/assemblyissues/hg002v1.1_issues.v4.bed"
if not os.path.exists("issues_v4.bed"): urllib.request.urlretrieve(U,"issues_v4.bed")
B='https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/annotation/JHULiftoff/v0.6/'
F=collections.defaultdict(lambda:collections.defaultdict(list)); bio=collections.Counter()
for h in ("mat","pat"):
    f=f"hg002.v1.1.loff.v0.6.{h}.gff.gz"
    if not os.path.exists(f): urllib.request.urlretrieve(B+f,f)
    for l in gzip.open(f,"rt"):
        if l[0]=="#": continue
        c=l.rstrip("\n").split("\t")
        if len(c)<9: continue
        if c[2] in("CDS","gene"): F[c[2]][c[0]].append((int(c[3])-1,int(c[4]))); bio[c[2]]+=1
def mg(v):
    o=[]
    for a,b in sorted(v):
        if o and a<=o[-1][1]: o[-1][1]=max(b,o[-1][1])
        else: o.append([a,b])
    return o
def run(types,label):
    I=collections.defaultdict(list)
    for l in open("issues_v4.bed"):
        c=l.split("\t")
        if types is None or c[3] in types: I[c[0]].append((int(c[1]),int(c[2])))
    I={k:mg(v) for k,v in I.items()}; n=sum(b-a for v in I.values() for a,b in v)
    for f in F:
        tot=ins=0
        for ch,v in F[f].items():
            m=mg(v); tot+=sum(b-a for a,b in m); J=I.get(ch,[]); j=0
            for a,b in m:
                while j<len(J) and J[j][1]<=a: j+=1
                k=j
                while k<len(J) and J[k][0]<b: ins+=min(b,J[k][1])-max(a,J[k][0]); k+=1
        print(label,"issue bp",n,f,"total",tot,"in",ins,"outside %.4f"%(100*(1-ins/tot)))
print(bio,list(F["CDS"])[:4],len(F["CDS"]))
run(None,"all v4"); run({"NucFlag","rDNA","GAP","Sniffles","Submitted"},"structural"); run({"NucFlag","rDNA"},"NucFlag+rDNA")
