#!/usr/bin/env python3
"""Copies of the ampliconic Y genes in each of the four assemblies, counted the same way in all.

The coding sequences of every protein-coding copy that CHM13 (chrY of HG002) carries are aligned to each chrY with minimap2 (splice:hq, secondary alignments kept).
Overlapping alignments are one locus; the locus keeps its best alignment. A locus is an intact copy if the alignment covers >=95% of the coding sequence and
the spliced target sequence starts with ATG and is open to within 5% of its end. Check: the CHM13 counts have to match the CHM13 annotation.
Output: results/gene_copies.tsv (counts), results/gene_loci.tsv (every locus)
"""
import collections, re, subprocess, sys
from pathlib import Path
A = Path(__file__).resolve().parent.parent; W, O = A / "work", A / "results"
MM = "/path/to/KOREF/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2"
ASM = ["KOREF1", "T2T_Yao", "CN1", "CHM13"]; FAM = ["TSPY", "RBMY", "DAZ", "CDY", "BPY2", "HSFY", "VCY", "PRY"]; RX = re.compile("(" + "|".join(FAM) + ")")
STOP = {"TAA", "TAG", "TGA"}; COMP = str.maketrans("ACGTN", "TGCAN")
def fa(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].strip(); d[n] = []
        else: d[n].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}
Q = {}; ann = collections.defaultdict(set); seen = set()
for h, s in fa(W / "cds.fa").items():
    f = h.split("\t") if "\t" in h else h.split(); m = RX.match(f[1]) if len(f) > 1 else None
    if m and "protein_coding" in h and f[1][:3] != "CDYL":
        ann[m[1]].add(f[1])
        if s not in seen: seen.add(s); Q[f"{m[1]}|{f[1]}|{f[0]}"] = s
(W / "amplicon_cds.fa").write_text("".join(f">{k}\n{v}\n" for k, v in Q.items())); print("queries", len(Q), {k: len(v) for k, v in ann.items()})
def splice(t, s, cg, strand):
    """aligned target sequence without introns, on the gene strand, and the number of matches"""
    o, p = [], s
    for n, c in re.findall(r"(\d+)([MIDN=X])", cg):
        n = int(n)
        if c in "M=XD": o.append(t[p:p + n]); p += n
        elif c == "N": p += n
    x = "".join(o); return x if strand == "+" else x[::-1].translate(COMP)
rows, cnt = [], collections.defaultdict(collections.Counter)
for a in ASM:
    t = next(iter(fa(W / f"{a}.fa").values())); out = subprocess.run([MM, "-cx", "splice:hq", "--eqx", "-N", "2000", "-p", "0.2", "--secondary=yes", "-f", "0", "-t", "32", W / f"{a}.fa", W / "amplicon_cds.fa"], capture_output=True, text=True, check=True).stdout
    H = []
    for l in out.splitlines():
        f = l.split("\t"); tg = dict(x.split(":", 2)[::2] for x in f[12:]); ql, qs, qe, ts, te = map(int, (f[1], f[2], f[3], f[7], f[8])); H.append((int(tg["AS"]), f[0], ql, qs, qe, f[4], ts, te, int(f[9]) / max(1, int(f[10])), tg["cg"]))
    used = []
    for fam in FAM:
        L = []
        for h in sorted((h for h in H if h[1].startswith(fam + "|")), key=lambda h: -h[0]):      # best first; a worse alignment of the same locus joins it
            for x in L:
                if h[6] < x[0][7] and h[7] > x[0][6]: x.append(h); break
            else: L.append([h])
        for x in L:
            best = None
            for h in x:      # any transcript of the family that is intact here
                cov = (h[4] - h[3]) / h[2]; s = splice(t, h[6], h[9], h[5]); c = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]; st = next((i for i, k in enumerate(c) if k in STOP), len(c))
                ok = cov >= .95 and s[:3] == "ATG" and st >= .95 * len(c) and len(s) >= .95 * h[2]
                if best is None or (ok and not best[0]): best = (ok, cov, h)
                if ok: break
            ok, cov, h = best
            if cov >= .5: rows.append((a, fam, h[6], h[7], h[5], h[1].split("|")[1], f"{cov:.3f}", f"{h[8]:.4f}", "intact" if ok else "other")); cnt[a][fam] += ok
(O / "gene_loci.tsv").write_text("assembly\tfamily\tstart\tend\tstrand\tbest_query\tcds_coverage\tidentity\tstatus\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
(O / "gene_copies.tsv").write_text("family\t" + "\t".join(ASM) + "\tCHM13_annotation\n" + "".join(f"{f}\t" + "\t".join(str(cnt[a][f]) for a in ASM) + f"\t{len(ann[f])}\n" for f in FAM)); print((O / "gene_copies.tsv").read_text())
