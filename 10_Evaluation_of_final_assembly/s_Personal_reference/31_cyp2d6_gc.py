"""Illumina depth of CYP2D6 against single-copy 500-bp windows of the same GC content (chr22:39-42.6 Mb, paternal haplotype)."""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify"; H = A.parent / "24_Hapmer_Regeneration/work/meryl"; Z = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release/assembly"; B = "/path/to/conda/envs/ribotin/bin/"; s0 = 39000000; s = pysam.FastaFile(str(Z / "KOREF1_HAP1.fa.gz")).fetch("chr22", s0, 42600000).upper(); (W / "c22.fa").write_text(">c22\n" + s + "\n")
DB = {"hap1": W / "hap1.k21.meryl", "hap2": W / "hap2.k21.meryl", "child": next(H.glob("child_illumina/*.k21.meryl")), "father": next(H.glob("parents/pat*.k21.meryl")), "mother": next(H.glob("parents/mat*.k21.meryl"))}
def look(k):
    a = np.zeros(len(s), int); r = subprocess.run(f"{B}meryl-lookup -wig-count -sequence {W}/c22.fa -mers {DB[k]} -threads 16", shell=True, capture_output=True, text=True).stdout
    for l in r.splitlines():
        if l[:1].isdigit(): p, v = l.split(); a[int(p) - 1] = int(float(v))
    return a
with ThreadPoolExecutor(5) as P: V = dict(zip(DB, P.map(look, DB)))
D = dict(child=18., father=14., mother=13.); R = []
for i in range(0, len(s) - 500, 500):
    u = (V["hap1"][i:i + 500] == 1) & (V["hap2"][i:i + 500] == 1)
    if u.sum() > 300: R.append((sum(c in "GC" for c in s[i:i + 500]) / 5, *[np.median(V[k][i:i + 500][u]) / D[k] / 2 for k in D]))
R = np.array(R); c = []
for a in (42376264, 42389974):
    for i in range(a - s0, a - s0 + 4300, 500):
        u = (V["hap1"][i:i + 500] == 2) & (V["hap2"][i:i + 500] == 1)
        if u.sum() > 100: c.append((sum(x in "GC" for x in s[i:i + 500]) / 5, *[np.median(V[k][i:i + 500][u]) / D[k] for k in D]))
c = np.array(c); print("windows", len(R))
for lo in range(35, 75, 5): x = R[(R[:, 0] >= lo) & (R[:, 0] < lo + 5)]; print(f"GC {lo}-{lo + 5}% n {len(x)} depth per copy", np.round(np.median(x[:, 1:], 0), 2) if len(x) else "", "10-90% child", np.round(np.quantile(x[:, 1], [.1, .9]), 2) if len(x) else "")
e = [np.median(R[np.abs(R[:, 0] - g) <= 2.5][:, 1:], 0) for g in c[:, 0]]; print("CYP2D6 GC", c[:, 0].mean(), "raw copies", np.round(np.median(c[:, 1:], 0), 2), "GC-corrected copies (child, father, mother)", np.round(np.median(c[:, 1:] / np.array(e), 0), 2))
