import sys,re,gzip
def fa(p):
    n,s=None,[]
    for l in (gzip.open(p,'rt') if p.endswith('gz') else open(p)):
        if l[0]=='>':
            if n: yield n,''.join(s).upper()
            n,s=l[1:].split()[0],[]
        else: s.append(l.strip())
    yield n,''.join(s).upper()
for p in sys.argv[1:]:
    k=e=b=0; print('##',p.split('/')[-1])
    for n,s in fa(p):
        if len(s)<3e7: continue
        x,y=s[:5000].count('CCCTAA'),s[-5000:].count('TTAGGG'); k+=1; e+=(x>100)+(y>100); b+=x>100 and y>100
        if not(x>100 and y>100): print('  missing',n,len(s),'start',x,'end',y)
    print('  scaffolds',k,'telomeric ends',e,'of',2*k,'both',b)
