#!/usr/bin/env python3
"""Repeat-context columns of Supplementary Table 4 (telomere, repeat, SD, satellite %) for the run-02 catalogue.

Same inputs and arithmetic as the submitted manuscript/publication/Tables/Supplementary/scripts/annotate_error_regions.py
(its gene part is annotate_catalogue_genes.py here). The old catalogue is annotated first and must reproduce the
submitted SupplementaryTable_QC_ErrorRegions_annotated.tsv. Writes work/{old,run02}.repeats.tsv and
results/tables/Supplementary_Table_6_run02.tsv (repeat + gene columns, 2,504 rows).
"""
import csv, subprocess, collections, tempfile, os
from pathlib import Path
R = Path("/path/to/KOREF")
P1 = R / "20_Projects/P1_TTAGGA_Resource"
A = P1 / "analyses/29_ErrorContext_Recompute"
K = Path("/path/to/KOREF")
BT = str(K / "Resources/Tools/bedtools")
AN = K / "Results/KOREF_Assembly/Repeat_Annotation"
f = "FinalASM.KOREF_S1.Trio_Specific.hap{n}.Reordered"
SRC = {"repeat_pct": f"{AN}/RepeatMasker/Hap{{n}}/{f}.fasta.rm.bed",
       "sd_pct": f"{AN}/Segmental_Duplication/Biser/Hap{{n}}/{f}.masked.SD.check_overlap.filt_overlap_50.err_lt10.merged.bed",
       "satellite_pct": f"{AN}/Centromere_Annotation/AlphaAnnotation/Hap{{n}}/{f}.fasta.rm.cenSat.bed"}
TIDK = {1: "Paternal", 2: "Maternal"}
COLS = ["telomere_pct", "repeat_pct", "sd_pct", "satellite_pct"]
run = lambda *a: subprocess.run([BT, *a], capture_output=True, text=True, check=True).stdout.splitlines()


def annotate(rows, tmp):
    out = [dict() for _ in rows]
    for n in (1, 2):
        e = f"{tmp}/e{n}.bed"
        with open(e, "w") as fo:
            for i, r in enumerate(rows):
                if r["haplotype"] == f"hap{n}":
                    fo.write(f'{r["chrom"].split("_")[0]}\t{r["start"]}\t{r["end"]}\t{i}\n')
        size = lambda i: int(rows[i]["size_bp"])
        pct = lambda bp, i: min(100.0, round(100.0 * bp / size(i), 2)) if size(i) else 0.0
        for c, src in SRC.items():
            b = f"{tmp}/{c}{n}.bed"
            if not os.path.exists(b):
                with open(src.format(n=n)) as fi, open(b, "w") as fo:
                    for l in fi:
                        if l.strip() and not l.startswith(("track", "#", "browser")):
                            fo.write("\t".join(l.rstrip("\n").split("\t")[:3]) + "\n")
            for l in run("coverage", "-a", e, "-b", b):
                p = l.split("\t"); out[int(p[3])][c] = pct(int(p[5]), int(p[3]))
        t = f"{tmp}/telo{n}.bed"; last = {}
        with open(K / f"Analysis/Telomere_FinalAssembly/results/tidk/FinalASM_hap{n}_{TIDK[n]}_telomeric_repeat_windows.tsv") as fi, open(t, "w") as fo:
            next(fi)
            for l in fi:
                p = l.split("\t"); s, w = last.get(p[0], 0), int(p[1]); last[p[0]] = w
                bp = min((int(p[2]) + int(p[3])) * 6, w - s)
                if w > s and bp > 0: fo.write(f"{p[0]}\t{s}\t{w}\t{bp}\n")
        acc = collections.defaultdict(float)
        for l in run("intersect", "-a", e, "-b", t, "-wo"):
            p = l.split("\t"); acc[int(p[3])] += int(p[7]) * (int(p[8]) / (int(p[6]) - int(p[5])))
        for i, r in enumerate(rows):
            if r["haplotype"] == f"hap{n}": out[i]["telomere_pct"] = pct(acc.get(i, 0.0), i)
    return out


rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
with tempfile.TemporaryDirectory() as tmp:
    res = {k: annotate(rd(A / f"work/catalogue_{k}.tsv"), tmp) for k in ("old", "run02")}
sub = rd(P1 / "manuscript/publication/Tables/Supplementary/SupplementaryTable_QC_ErrorRegions_annotated.tsv")
assert len(sub) == len(res["old"]) == 2510
bad = [(i, c, s[c], o[c]) for i, (s, o) in enumerate(zip(sub, res["old"])) for c in COLS if abs(float(s[c]) - o[c]) > 1e-9]
print(f"old catalogue vs submitted table: {2510 * 4 - len(bad)} of {2510 * 4} cells identical", bad[:8])
assert not bad
new, genes = rd(A / "work/catalogue_run02.tsv"), rd(A / "work/run02.genes.tsv")
head = ["tool", "haplotype", "chrom", "start", "end", "error_type", "size_bp"]
with open(A / "results/tables/Supplementary_Table_6_run02.tsv", "w") as fo:
    print(*head, *COLS, "n_genes", "genes", sep="\t", file=fo)
    for r, x, g in zip(new, res["run02"], genes, strict=True):
        assert all(r[c] == g[c] for c in head)
        print(*(r[c] for c in head), *(x[c] for c in COLS), g["n_genes"], g["genes"], sep="\t", file=fo)
print("run02 rows", len(new))
