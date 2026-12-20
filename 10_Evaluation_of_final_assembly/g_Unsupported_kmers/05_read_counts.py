import collections
def rd(f): return {l.split()[0]:int(l.split()[1]) for l in open(f)}
q=rd("q.txt"); cnt={p:{k:v-q[k] for k,v in rd(f"x_{p}.txt").items()} for p in("hifi","illumina")}
tr=str.maketrans("ACGT","TGCA")
R=collections.defaultdict(collections.Counter)
it=open("q.fa")
for a in it:
    s=next(it).strip(); h,c,p,d=a[1:].split("|"); d=int(d)
    r=s.translate(tr)[::-1]; k=s if s in q else r; assert k in q
    z="end<3kb" if d<3000 else "end<15kb" if d<15000 else "interior"
    R[h,z][f"hifi={cnt['hifi'].get(k,0)} ill={cnt['illumina'].get(k,0)}"]+=1
for x in sorted(R): print(x,sum(R[x].values()),dict(R[x].most_common()))
