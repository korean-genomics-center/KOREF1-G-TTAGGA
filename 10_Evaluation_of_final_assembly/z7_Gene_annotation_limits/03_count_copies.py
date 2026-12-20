#!/usr/bin/env python3
"""Copies of four gene families in every haplotype (Figure 21E shows REXO1L), from work/paf/<assembly>.paf (02_map_families.sh).
A copy is a locus where an alignment covers at least 95% of a query of the family (CDS for POTE, NPIPA, NPIPB; processed pseudogene for REXO1L)
with at least 90% identity (matches / (matches + mismatches + inserted + deleted bases), from the cs/cg string; introns not counted).
Overlapping alignments of one family on the same sequence are one locus. Check: GRCh38 against the GENCODE v49 gene list (work/family_genes.tsv).
Output: results/family_copies.tsv, results/family_loci.tsv"""
import re, collections
from pathlib import Path
A = Path(__file__).resolve().parent.parent; W = A / "work"; O = A / "results"
ASM = ["KOREF1_pat", "KOREF1_mat", "CN1_pat", "CN1_mat", "YAO_pat", "YAO_mat", "HG002_pat", "HG002_mat", "I002C_pat", "I002C_mat", "CHM13", "GRCh38"]
FAM = ["REXO1L", "POTE", "NPIPA", "NPIPB"]; COV, IDN = 0.95, 0.90
rows, cnt = [], collections.defaultdict(collections.Counter)
for a in ASM:
    H = []
    for l in open(W / f"paf/{a}.paf"):
        f = l.rstrip("\n").split("\t"); tg = dict((x[:2], x[5:]) for x in f[12:])
        q = f[0].split("|"); ql, qs, qe, ts, te = int(f[1]), int(f[2]), int(f[3]), int(f[7]), int(f[8])
        ops = collections.Counter()
        for n, c in re.findall(r"(\d+)([=XIDN])", tg["cg"]): ops[c] += int(n)
        idn = ops["="] / max(1, ops["="] + ops["X"] + ops["I"] + ops["D"])
        H.append((int(tg["AS"]), q[0], q[1], (qe - qs) / ql, idn, f[5], ts, te))
    for fam in FAM:
        L = []
        for h in sorted((h for h in H if h[1] == fam), key=lambda h: -h[0]):
            for x in L:
                if h[5] == x[0][5] and h[6] < x[0][7] and h[7] > x[0][6]: x.append(h); break
            else: L.append([h])
        for x in L:
            ok = [h for h in x if h[3] >= COV and h[4] >= IDN]; b = max(ok or x, key=lambda h: (h[3] >= COV and h[4] >= IDN, h[0]))
            if max(h[3] for h in x) >= .5: rows.append((a, fam, b[5], b[6], b[7], b[2], f"{b[3]:.3f}", f"{b[4]:.4f}", "copy" if ok else "partial"))
            cnt[a][fam] += bool(ok)
(O / "family_loci.tsv").write_text("assembly\tfamily\tsequence\tstart\tend\tbest_query\tquery_coverage\tidentity\tstatus\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
gen = collections.Counter(l.split("\t")[0] for l in list(open(W / "family_genes.tsv"))[1:])
(O / "family_copies.tsv").write_text("family\t" + "\t".join(ASM) + "\tGENCODE_genes\n" + "".join(f"{f}\t" + "\t".join(str(cnt[a][f]) for a in ASM) + f"\t{gen[f]}\n" for f in FAM))
print((O / "family_copies.tsv").read_text())
