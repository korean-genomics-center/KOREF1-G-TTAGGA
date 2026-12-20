#!/usr/bin/env python3
"""Which kind of sequence needed polishing: net corrections (script 07) by genome region and by local sequence, observed over expected.
Region (exclusive, as in Table 10): telomere > SD... order as analysis 40 (rDNA, satellite, SD, telomere, unique). Local sequence (exclusive, on the final assembly):
homopolymer (>= 8 bp) > dinucleotide repeat (>= 12 bp) > other simple repeat or low complexity (RepeatMasker) > SINE > LINE > LTR > DNA > none. An edit counts for a class if it touches it (1 bp margin for tandem repeats).
Outputs: results/edits_by_context.tsv; results/edits_by_class.tsv (one class per edit, for Figure 4C: satellite, rDNA and telomere arrays keep their class although they are tandem repeats)"""
import gzip, os, re, sys, csv
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pysam
D = Path(__file__).resolve().parents[1]; P1 = D.parents[1]; REL = P1 / "docs/revision_R1/ZENODO_KOREF1_release/release"; sys.dont_write_bytecode = True; os.environ["FLAGGER_RUN"] = "run02"; os.environ.setdefault("ERRSET_DIR", __import__("tempfile").gettempdir())
sys.path.insert(0, str(P1 / "analyses/22_Flagger_SecPhase_KnownIssues/scripts")); from build_fig2_tracks import annotation
LOC = ["none", "DNA", "LTR", "LINE", "SINE", "simple", "dinucleotide", "homopolymer"]; CL = ["other", "interspersed repeat", "SD", "satellite", "rDNA or telomere", "short tandem repeat", "homopolymer"]; REG = ["unique", "rDNA", "satellite", "SD", "telomere"]
def one(a):
    h, c, ed, an = a; seq = pysam.FastaFile(str(REL / f"assembly/KOREF1_HAP{h}.fa.gz")).fetch(c).upper(); n = len(seq); loc = np.zeros(n, np.int8); reg = np.zeros(n, np.int8)
    for i, k in ((4, "tel"), (3, "sd"), (2, "sat"), (1, "rdna")):
        for s, e in an[k]: reg[int(s):int(e)] = i
    M = {"DNA": 1, "LTR": 2, "LINE": 3, "SINE": 4, "Simple_repeat": 5, "Low_complexity": 5}; R = defaultdict(list)
    for l in pysam.TabixFile(str(REL / f"annotation/repeats/KOREF1_HAP{h}.repeatmasker.bed.gz")).fetch(c):
        t = l.split("\t"); k = M.get(t[9].rstrip("?").split("/")[0])
        if k: R[k].append((int(t[1]), int(t[2])))
    for k in sorted(R):
        for s, e in R[k]: loc[s:e] = k
    for m in re.finditer(r"(?=([ACGT]{2}))\1(?:\1){5,}", seq):
        if m[0][0] != m[0][1]: loc[m.start():m.end()] = 6
    for m in re.finditer(r"A{8,}|C{8,}|G{8,}|T{8,}", seq): loc[m.start():m.end()] = 7
    out = Counter()
    for i in range(8):
        for j in range(5): out["bp", REG[j], LOC[i]] += int(((loc == i) & (reg == j)).sum())
    for s, e, k in ed: out[k, REG[int(reg[s:e].max()) if reg[s:e].any() else 0], LOC[int(loc[max(0, s - 1):e + 1].max())]] += 1
    # one class per base: short tandem repeats first, then region, then interspersed repeats
    cl = np.zeros(n, np.int8); cl[(loc >= 1) & (loc <= 4)] = 1; cl[reg == 3] = 2; cl[reg == 2] = 3; cl[(reg == 1) | (reg == 4)] = 4; cl[(loc == 5) | (loc == 6)] = 5; cl[loc == 7] = 6; cl[((loc >= 5)) & ((reg == 2) | (reg == 4))] = np.where(reg[((loc >= 5)) & ((reg == 2) | (reg == 4))] == 2, 3, 4)
    for i in range(7): out["bp", "one", CL[i]] += int((cl == i).sum())
    for s, e, k in ed:      # SNVs and indels: the edited base and its neighbours; SVs and replaced segments: the class of most bases
        v = cl[max(0, s - 1):e + 1]; out[k, "one", CL[int(v.max()) if k in ("SNV", "indel") else int(np.bincount(cl[s:e]).argmax())]] += 1
    return h, out
if __name__ == "__main__":
    E = defaultdict(list)
    for r in csv.DictReader(gzip.open(D / "results/edits_on_final.tsv.gz", "rt"), delimiter="\t"):
        if r["net_correction"] == "1": E[1 if r["haplotype"] == "paternal" else 2, r["chrom"]].append((int(r["start"]), int(r["end"]), r["kind"]))
    J = [(h, c, E.get((h, c), []), a) for h in (1, 2) for c, a in annotation(h).items()]; T = Counter()
    with ProcessPoolExecutor(24) as ex:
        for h, o in ex.map(one, J): T.update({(h,) + k: v for k, v in o.items()})
    with open(D / "results/edits_by_context.tsv", "w") as f:
        f.write("haplotype\tregion\tlocal\tbp\tSNV\tindel\tSV\tcontig\n")
        for h in (1, 2):
            for g in REG:
                for l in LOC: f.write("\t".join(map(str, ["paternal" if h == 1 else "maternal", g, l] + [T[h, k, g, l] for k in ("bp", "SNV", "indel", "SV", "contig")])) + "\n")
    with open(D / "results/edits_by_class.tsv", "w") as f:
        f.write("class\tbp\tSNV\tindel\tSV\tcontig\n"); X = {(k, c): T[1, k, "one", c] + T[2, k, "one", c] for k in ("bp", "SNV", "indel", "SV", "contig") for c in CL}
        for c in CL: f.write("\t".join(map(str, [c] + [X[k, c] for k in ("bp", "SNV", "indel", "SV", "contig")])) + "\n")
        for k in ("bp", "SNV", "indel", "SV", "contig"): t = sum(X[k, c] for c in CL); print(k, t, {c: (f"{100 * X[k, c] / t:.1f}%", f"{X[k, c] / t / (X['bp', c] / sum(X['bp', q] for q in CL)):.1f}x") for c in CL})
    T = Counter({k: v for k, v in T.items() if k[2] != "one"})
    for nm, ix, V in (("region", 2, REG), ("local", 3, LOC)):
        print(nm); bt = sum(v for k, v in T.items() if k[1] == "bp")
        for k in ("SNV", "indel", "SV", "contig"):
            et = sum(v for q, v in T.items() if q[1] == k); print(f"  {k} n={et}", {x: (n := sum(v for q, v in T.items() if q[1] == k and q[ix] == x), f"{100 * n / et:.1f}%", f"{n / et / (sum(v for q, v in T.items() if q[1] == 'bp' and q[ix] == x) / bt):.2f}x") for x in V})
        print("  genome %", {x: round(100 * sum(v for q, v in T.items() if q[1] == "bp" and q[ix] == x) / bt, 2) for x in V})
