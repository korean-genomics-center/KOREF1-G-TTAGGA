"""Genome-wide numbers of panel A from whole-chromosome alignments (script 29), next to the 5-kb tiles. usage: 32_compare_methods.py <directory of 29>"""
import collections, re, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, pysam
A = Path(__file__).resolve().parents[1]; Z = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; CS = re.compile(r"([:*+\-])([0-9a-z]+)"); CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
def run(a):
    h, k = a; f = pysam.FastaFile(str(Z / f"KOREF1_HAP{h}.fa.gz")); C = [c for c in CH if c in f.references]; st = {c: np.zeros(f.get_reference_length(c), np.uint8) for c in C}   # 0 no counterpart, 1 same base, 2 other base
    L = [l.rstrip("\n").split("\t") for l in open(Path(sys.argv[1]) / f"hap{h}.{k}.paf")]
    for x in sorted((x for x in L if x[0] in st), key=lambda x: int(x[9])):       # the longest alignment is written last
        s = st[x[0]]; fw = x[4] == "+"; p = int(x[2]) if fw else int(x[3])
        for o, v in CS.findall(next(z for z in x[12:] if z.startswith("cs:Z:"))[5:]):
            if o == "-": continue
            n = int(v) if o == ":" else 1 if o == "*" else len(v); i = p if fw else p - n
            if o == ":": s[i:i + n] = 1
            elif o == "*": s[i] = 2
            p += n if fw else -n
    un = sum(int((s == 0).sum()) for s in st.values()); mm = sum(int((s == 2).sum()) for s in st.values()); cg = ch = ab = 0
    for c, s in st.items():
        q = np.frombuffer(f.fetch(c).upper().encode(), np.uint8); y = np.flatnonzero((q[:-1] == 67) & (q[1:] == 71)); z = (s[y] == 0) | (s[y + 1] == 0); cg += len(y); ab += int(z.sum()); ch += int((~z & ((s[y] == 2) | (s[y + 1] == 2))).sum())
    return h, k, un, mm, cg, ab, ch
if __name__ == "__main__":
    with Pool(4) as P: R = P.map(run, [(h, k) for k in ("grch38", "chm13") for h in (1, 2)], chunksize=1)
    d = pd.DataFrame(R, columns="hap ref unaligned mismatch cpg cpg_absent cpg_changed".split()); d["cpg_missing"] = d.cpg_absent + d.cpg_changed; t = pd.read_csv(A / "work/layers_summary.tsv", sep="\t", index_col=0)
    for a, b in (("unaligned", "unaligned"), ("mismatch", "mismatch"), ("cpg_absent", "cpg_absent"), ("cpg_changed", "cpg_changed")): d["tiles_" + a] = [t.loc[f"{b}_h{h}", k] for h, k in zip(d.hap, d.ref)]
    d.to_csv(A / "results/genomewide_two_methods.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(d.T.to_string()); print(d.groupby("ref")[["unaligned", "tiles_unaligned", "mismatch", "tiles_mismatch", "cpg_missing"]].mean().to_string())
