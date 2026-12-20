"""Share of the bases flagged by each tool that lies inside the sequence called within the 157 loci (>= 2 tools). usage: ERRSET dir as argument; prints tool_agreement.txt"""
import importlib, os, sys; from collections import defaultdict
P1 = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource"; os.environ["FLAGGER_RUN"] = "run02"; os.environ["ERRSET_DIR"] = sys.argv[1]; sys.path[:0] = [P1 + "/analyses/34_NucFlag_ClassSummary/scripts", P1 + "/analyses/22_Flagger_SecPhase_KnownIssues/scripts"]
A = importlib.import_module("01_annotate_nucflag"); import build_error_bins as be, figure_utils_run02 as fu
o = defaultdict(lambda: [0, 0, 0])
for h in (1, 2):
    iv = defaultdict(list); n = fu.fasta_lengths_from_fai(fu.hap_path(h, "fai")); ck = defaultdict(list); lc = defaultdict(list)
    for c, s, e, _ in A.read_bed(A.CALLED[h]): ck[c].append((s, e))
    ck = {c: A.IvIndex(v) for c, v in ck.items()}
    for p in ("HiFi", "ONT"):
        d = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[p][h], hap=h)
        for lab, g in d[d.label.isin(["Err", "Dup", "Col"])].groupby("label"):
            x = list(zip(g.chr, g.start.astype(int), g.end.astype(int))); iv[f"Flagger {p}"] += x; iv[f"Flagger {p} {lab}"] += x
        for l in open(A.NUC[p]):
            q = l.rstrip("\n").split("\t")
            if l[0] != "#" and len(q) > 4 and A.GROUP.get(q[3]) == "structural" and A.to_hap(q[0])[0] == h: iv[f"NucFlag {p}"].append((A.to_hap(q[0])[1], int(q[1]), int(q[2]))); iv[f"NucFlag {p} {q[3]}"].append((A.to_hap(q[0])[1], int(q[1]), int(q[2])))
    iv["GCI"] = be.gci_intervals(h); iv["CRAQ"] = be.craq_intervals(h)
    for t, v in iv.items():
        g = defaultdict(list); [g[x[0]].append((max(0, int(x[1])), min(int(x[2]), n[x[0]]))) for x in v if x[0] in n]
        for c, w in g.items():
            for s, e in A.merge(w): o[t][0] += e - s; o[t][1] += ck[c].ov(s, e) if c in ck else 0; o[t][2] += 1
for t in sorted(o): print(f"{t:28s} {o[t][0] / 1e6:8.3f} Mb  confirmed {100 * o[t][1] / o[t][0]:5.1f}%  n={o[t][2]}")
