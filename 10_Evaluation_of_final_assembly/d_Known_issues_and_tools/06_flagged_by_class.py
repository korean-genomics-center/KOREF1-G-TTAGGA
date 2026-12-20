#!/usr/bin/env python3
"""Sequence flagged by each evaluation tool, by exclusive sequence class (classes of script 01: rDNA > low-confidence interval > satellite > SD > other), both haplotypes.
Input of panel A of the merged figure (script 07). Output: results/tables/flagged_by_class.tsv (bp)."""
import importlib, os, sys
from pathlib import Path
sys.dont_write_bytecode = True; H = Path(__file__).resolve().parent; P1 = H.parents[2]; os.environ["FLAGGER_RUN"] = "run02"
os.environ.setdefault("ERRSET_DIR", __import__("tempfile").gettempdir()); sys.path[:0] = [str(H), str(P1 / "analyses/22_Flagger_SecPhase_KnownIssues/scripts")]
A = importlib.import_module("01_annotate_nucflag"); import build_error_bins as be, figure_utils_run02 as fu
from collections import defaultdict
T = ["Assembly", "Flagger HiFi", "Flagger ONT", "NucFlag HiFi", "NucFlag ONT", "NucFlag HiFi+ONT", "GCI", "CRAQ"]; K = A.CLASSES; out = {t: defaultdict(int) for t in T}
for h in (1, 2):
    ann = A.build_annotation(h); iv = {t: [] for t in T}; iv["Assembly"] = [(c, 0, a["len"]) for c, a in ann.items()]
    for p in ("HiFi", "ONT"):
        d = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[p][h], hap=h); d = d[d.label.isin(["Err", "Dup", "Col"])]; iv[f"Flagger {p}"] = list(zip(d.chr, d.start.astype(int), d.end.astype(int)))
        for l in open(A.NUC[p]):
            q = l.rstrip("\n").split("\t")
            if l[0] == "#" or len(q) < 5 or A.GROUP.get(q[3]) != "structural": continue
            hh, c = A.to_hap(q[0])
            if hh == h: iv[f"NucFlag {p}"].append((c, int(q[1]), int(q[2])))
    iv["NucFlag HiFi+ONT"] = iv["NucFlag HiFi"] + iv["NucFlag ONT"]; iv["GCI"] = [x[:3] for x in be.gci_intervals(h)]; iv["CRAQ"] = [x[:3] for x in be.craq_intervals(h)]
    cds = defaultdict(list); [cds[r[0]].append((int(r[1]), int(r[2]))) for r in (l.rstrip("\n").split("\t") for l in open(P1 / f"analyses/40_KnownIssues_Landscape/work/cds_hap{h}.bed")) if r[4] == "protein_coding" and r[6] in ("protein_coding", ".")]; cds = {c: A.IvIndex(v) for c, v in cds.items()}
    for t in T:
        g = defaultdict(list); [g[c].append((max(0, int(s)), min(int(e), ann[c]["len"]))) for c, s, e in iv[t] if c in ann]
        for c, v in g.items():
            for s, e in A.merge(v):
                out[t]["total"] += e - s; out[t]["CDS"] += cds[c].ov(s, e) if c in cds else 0
                for k in K: out[t][k] += ann[c]["cls"][k].ov(s, e)
with open(A.OUT / "flagged_by_class.tsv", "w") as f:
    f.write("\t".join(["tool"] + K + ["total", "CDS"]) + "\n")
    for t in T:
        assert sum(out[t][k] for k in K) == out[t]["total"], t
        f.write("\t".join([t] + [str(out[t][k]) for k in K + ["total", "CDS"]]) + "\n"); print(t, f"{out[t]['total'] / 1e6:.3f} Mb", {k: round(100 * out[t][k] / out[t]["total"], 1) for k in K}, "CDS", out[t]["CDS"])
