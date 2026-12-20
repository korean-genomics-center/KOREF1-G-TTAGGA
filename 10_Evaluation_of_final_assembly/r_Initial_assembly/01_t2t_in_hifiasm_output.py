"""Telomeres and N-gaps in the primary hifiasm trio output (read only), before scaffolding or gap closing.
Telomere rule = Methods: terminal 5 kb with >100 canonical motifs (CCCTAA at the start, TTAGGG at the end)."""
import re, glob, sys
from pathlib import Path
H = Path("/path/to/KOREF/Results/KOREF_Assembly/Initial_Assembly/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option")
OUT = Path(__file__).resolve().parent.parent / "results/hifiasm_primary_sequences.tsv"

def fa(p):
    n, s = None, []
    for l in open(p):
        if l[0] == ">":
            if n: yield n, "".join(s).upper()
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    yield n, "".join(s).upper()

rows = []
for h in (1, 2):
    for n, s in fa(glob.glob(str(H / f"*hap{h}.p_ctg.fasta"))[0]):
        a, b = s[:5000].count("CCCTAA"), s[-5000:].count("TTAGGG")
        g = [m.end() - m.start() for m in re.finditer("N+", s)]
        rows.append((f"hap{h}", n, len(s), a, b, a > 100, b > 100, len(g), sum(g)))
with open(OUT, "w") as o:
    print("haplotype", "sequence", "length", "CCCTAA_first5kb", "TTAGGG_last5kb", "telomere_start", "telomere_end", "N_gaps", "N_bp", sep="\t", file=o)
    for r in rows: print(*r, sep="\t", file=o)
for h in ("hap1", "hap2"):
    r = [x for x in rows if x[0] == h]; L = sorted((x[2] for x in r), reverse=True); t = sum(L); c = 0
    for l in L:
        c += l
        if c >= t / 2: break
    ctg = [x for x in r if x[7] == 0]
    both = [x for x in r if x[5] and x[6]]
    print(h, "n", len(r), "bp", t, "N50", l, "max", L[0], "with N", len(r) - len(ctg), "N-gaps", sum(x[7] for x in r),
          "| T2T", len(both), "of which gapless", sum(x[7] == 0 for x in both), "| one end", sum(x[5] != x[6] for x in r),
          "| telomeric ends", sum(x[5] + x[6] for x in r), "| >=40 Mb", sum(l >= 4e7 for l in L), "bp in >=10 Mb %.3f" % (sum(l for l in L if l >= 1e7) / t))
