"""Checks every data file of the release: coordinates against the assembly, sorting, index, column count, intervals, bases."""
import sys, glob, os, pysam, pyBigWig, re
R = sys.argv[1]; N = {}
for n in ("KOREF1_HAP1", "KOREF1_HAP2", "KOREF1_MT"):
    N[n] = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{R}/assembly/{n}.fa.gz.fai")}
bad = 0
print("file\tcolumns\trecords\tcontigs\tsummed_bp\tproblems")
for f in sorted(glob.glob(R + "/**/*", recursive=True)):
    if os.path.isdir(f) or f.endswith((".tbi", ".fai", ".gzi")): continue
    b = os.path.relpath(f, R); h = next((n for n in N if n in os.path.basename(f)), None); P = []
    if os.path.getsize(f) == 0: P.append("empty")
    if h is None: P += [] if f.endswith((".tsv", ".cmap.gz", ".maps.gz")) else ["no haplotype in name"]
    elif f.endswith(".bw"):
        w = pyBigWig.open(f); H = w.header(); n = H["nBasesCovered"]
        if dict(w.chroms()) != N[h]: P.append(f"contigs {len(w.chroms())}/{len(N[h])}" + ("" if all(N[h].get(c) == l for c, l in w.chroms().items()) else " LENGTH DIFFERS"))
        print(b, 1, "-", len(w.chroms()), f"{n} mean={H['sumData']/n:.2f} max={H['maxVal']:.1f}", ";".join(P) or "ok", sep="\t"); bad += bool(P); continue
    elif f.endswith((".bed.gz", ".gff3.gz", ".bedpe.gz")):
        g = f.endswith(".gff3.gz"); n = s = 0; C = set(); cols = set(); last = None; seen = set(); o = 0; e = set(); txt = set()
        for l in pysam.BGZFile(f):
            l = l.decode()
            if l.startswith("#"):
                if re.search(r"/home", l): e.add("private header")
                continue
            x = l.split("\t"); n += 1; cols.add(len(x)); c = x[0]; a, z = (int(x[3]) - 1, int(x[4])) if g else (int(x[1]), int(x[2]))
            if c not in N[h]: e.add("unknown contig " + c); continue
            if not (0 <= a < z <= N[h][c]): e.add("outside contig" if z > N[h][c] or a < 0 else "zero length")
            if last and last[0] == c and a < last[1]: e.add("unsorted")
            if last and last[0] != c and c in seen: e.add("contig split")
            seen.add(c); last = (c, a); s += z - a; C.add(c)
            if re.search(r"/home", l): e.add("private text")
        P += sorted(e)
        if len(cols) > 1: P.append(f"columns {sorted(cols)}")
        if not os.path.exists(f + ".tbi"): P.append("no index")
        elif set(pysam.TabixFile(f).contigs) != C: P.append("index contigs differ")
        print(b, max(cols, default=0), n, len(C), s, ";".join(P) or "ok", sep="\t"); bad += bool(P); continue
    print(b, "-", "-", "-", os.path.getsize(f), ";".join(P) or "ok", sep="\t"); bad += bool(P)
print("files with remarks:", bad)
