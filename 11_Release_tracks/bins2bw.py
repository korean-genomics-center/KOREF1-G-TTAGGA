"""Write one haplotype of a binned depth table as bigWig. Usage: bins2bw.py bins.tsv 1|2 assembly.fai out.bw"""
import sys, pandas as pd, pyBigWig
src, hap, fai, out = sys.argv[1:]
size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
d = pd.read_csv(src, sep="\t", names=["c", "s", "e", "v"], dtype={"c": "category"})
w = pyBigWig.open(out, "w"); w.addHeader(list(size.items()))
for c, n in size.items():
    x = d[d.c == (c if c in ("chrX", "chrY") else f"{c}_Hap{hap}")]
    assert len(x) and x.e.max() == n, (c, n, x.e.max())
    w.addEntries([c] * len(x), x.s.tolist(), ends=x.e.tolist(), values=x.v.astype(float).tolist())
w.close()
