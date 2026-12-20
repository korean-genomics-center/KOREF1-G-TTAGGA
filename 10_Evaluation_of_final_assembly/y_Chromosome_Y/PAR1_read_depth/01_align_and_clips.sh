exec </dev/null
W=/path/to/tmp/par; cd $W
export PATH=/path/to/conda/envs/asca/bin:$PATH; MM=/path/to/conda/envs/ribotin/bin/minimap2
/path/to/conda/bin/python3 - <<'P'
import subprocess,re
o=open("clips.fa","w")
for l in subprocess.Popen(["samtools","view","oy.bam"],stdout=subprocess.PIPE,text=True).stdout:
    f=l.split("\t"); c=re.findall(r"(\d+)([MIDNSHP=X])",f[5]); p=int(f[3]); e=p+sum(int(k) for k,x in c if x in"MDN=X"); s=f[9]
    if c[-1][1]=="S" and int(c[-1][0])>2000 and 787000<=e<788000: o.write(f">R_{f[0]}\n{s[-int(c[-1][0]):]}\n")
    if c[0][1]=="S" and int(c[0][0])>2000 and 786000<=p<788000: o.write(f">L_{f[0]}\n{s[:int(c[0][0])]}\n")
P
$MM -cx map-ont -t16 --secondary=no cx.fa clips.fa 2>/dev/null > clips.paf
/path/to/conda/bin/python3 - <<'P'
import collections
b={}
for l in open("clips.paf"):
    f=l.split("\t")
    if f[0] not in b or int(f[10])>int(b[f[0]][10]): b[f[0]]=f
for s in"RL":
    v=[x for k,x in b.items() if k[0]==s]; print(s,"reads",len(v),"clip lengths",sorted(int(x[1]) for x in v)[-5:]); print("  CHM13 chrX start",collections.Counter(int(x[7])//2000*2000 for x in v).most_common(5),"end",collections.Counter(int(x[8])//2000*2000 for x in v).most_common(4))
P
echo "CHM13 genes in 759-1374 kb:"; ls /path/to/KOREF/Resources/ReferenceTranscriptome_CHM13 | head
K=/path/to/KOREF; du -sh $K/Results/KOREF_Assembly 2>/dev/null | head -1
timeout 300 find -L $K/Results/KOREF_Assembly \( -iname '*.fa' -o -iname '*.fasta' -o -iname '*.fa.gz' \) -size +2500M -size -7000M 2>/dev/null | grep -vi "fastq\|reads\|ccs" | sed "s#$K/Results/KOREF_Assembly/##" | head -70
