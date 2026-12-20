#!/usr/bin/env python3
"""Position of every polishing edit on the final assembly, and the functional elements it touched.

Each of the 13 steps (rounds 1-4 and 8: SV then SNV/indel by bcftools consensus; rounds 5-7: low-QV segments replaced by contigs) edited
the output of the step before. An edit is placed in the coordinates of its own output, then carried through every later step: a position
moves by the summed length change of the edits that end before it, and a position inside an edited span moves to that span.
The final assembly of the release is the output of round 8 (same lengths per chromosome).
Check: every SNV is looked up in the final sequence; it must carry the ALT base unless a later step edited that base again.

Net corrections (see below) are placed on the final assembly with their functional context (final coordinates; the gene annotation, cCREs and CpG islands of the release):
  CDS > UTR > promoter (protein-coding TSS +-1 kb) > intron > intergenic, for protein-coding transcripts; plus overlap with cCREs and CpG islands.
  Expected = share of the haplotype sequence in each class. Indels in CDS whose length is not a multiple of 3 shift the reading frame.
Inputs : results/consensus_runs_all.tsv, results/manual_replacements_detail.tsv (scripts 01, 02); the VCFs and release files named there.
Outputs: results/edits_on_final.tsv.gz (one row per edit), results/edits_functional_summary.tsv, results/edits_cds_genes.tsv, results/edits_per_mb.tsv (net corrections per 1-Mb bin)
"""
import csv, gzip, os, re, sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pysam

D = Path(__file__).resolve().parents[1]; RES = D / "results"
R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
REL = Path(os.environ.get("KOREF_RELEASE", f"{R}/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release"))
VCF = [(1, "R1", "SV", "Bcftools_Consensus.Polish_R1.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1757475635"),
       (2, "R1", "SNV", "Bcftools_Consensus.Round1.Hap{h}.SNVcall.1758045919"),
       (3, "R2", "SV", "Bcftools_Consensus.Polish_R2.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1758280850"),
       (4, "R2", "SNV", "Bcftools_Consensus.Round2.Hap{h}.SNVcall.1758700512"),
       (5, "R3", "SV", "Bcftools_Consensus.Polish_R3.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1758812298"),
       (6, "R3", "SNV", "Bcftools_Consensus.Round3.Hap{h}.SNVcall.1759310135"),
       (7, "R4", "SV", "Bcftools_Consensus.Polish_R4.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1759560487"),
       (8, "R4", "SNV", "Bcftools_Consensus.Round4.Hap{h}.SNVcall.1760021935"),
       (12, "R8", "SV", "Bcftools_Consensus.Polish_R8.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.Merfin_polish.polish.1760864365"),
       (13, "R8", "SNV", "Bcftools_Consensus.Round8.Hap{h}.SNVcall.1761479938")]
MAN = [(9, "R5"), (10, "R6"), (11, "R7")]
runs = {r["script_id"]: r for r in csv.DictReader(open(RES / "consensus_runs_all.tsv"), delimiter="\t")}
man = list(csv.DictReader(open(RES / "manual_replacements_detail.tsv"), delimiter="\t"))

def edits(h):
    """order -> chrom -> sorted [(start0, end0, newlen, kind, ref, alt)] in the input coordinates of that step"""
    out = {}
    for o, rnd, st, sid in VCF:
        e = defaultdict(list)
        with gzip.open(runs[sid.format(h=h)]["vcf"], "rt") as f:
            for l in f:
                if l[0] == "#": continue
                t = l.rstrip("\n").split("\t"); ref, alts = t[3], t[4].split(","); gt = t[9].split(":")[0] if len(t) > 9 else "1"
                nz = [int(a) for a in gt.replace("|", "/").split("/") if a not in (".", "") and int(a) > 0]
                if not nz: continue
                alt = alts[max(nz) - 1]
                if alt.startswith("<") or alt == "*": continue
                d = len(alt) - len(ref); k = "SNV" if d == 0 else "SV" if abs(d) >= 50 else "indel"
                p = int(t[1]) - 1; e[t[0]].append((p, p + len(ref), len(alt), k, ref, alt))
        out[o] = (rnd, e)
    for o, rnd in MAN:
        e = defaultdict(list)
        for r in man:
            if r["round"] == rnd and r["haplotype"] == f"hap{h}":
                s = int(r["lowqv_start"]); e[r["chr"]].append((s, s + int(r["original_len"]), int(r["replace_len"]), "contig", "", ""))
        out[o] = (rnd, e)
    for o in out:
        for c in out[o][1]:
            v = sorted(out[o][1][c]); out[o][1][c] = v
            assert all(a[1] <= b[0] for a, b in zip(v, v[1:])), (h, o, c, "overlapping edits")
    return out

class Step:
    """maps input coordinates of one step to its output coordinates"""
    def __init__(self, ev):
        self.m = {}
        for c, v in ev.items():
            st = np.array([x[0] for x in v]); en = np.array([x[1] for x in v]); nl = np.array([x[2] for x in v]); d = nl - (en - st)
            self.m[c] = (st, en, nl, np.concatenate([[0], np.cumsum(d)]))
    def __call__(self, c, p):
        if c not in self.m: return p
        st, en, nl, cs = self.m[c]; i = bisect_right(en, p)      # edits ending at or before p
        q = p + cs[i]
        if i < len(st) and st[i] <= p:      # inside edit i
            q = st[i] + cs[i] + min(p - st[i], max(nl[i] - 1, 0))
        return int(q)

rows = []
for h in (1, 2):
    E = edits(h); order = sorted(E); steps = {o: Step(E[o][1]) for o in order}
    for o in order:
        rnd, ev = E[o]; later = [steps[x] for x in order if x > o]
        for c, v in ev.items():
            st, en, nl, cs = steps[o].m[c]
            for i, (s, e, n, k, ref, alt) in enumerate(v):
                a = s + cs[i]; b = a + max(n, 1)      # span of the edit in the output of its own step (a deletion keeps 1 bp)
                for f in later: a, b = f(c, a), f(c, b - 1) + 1
                rows.append((h, c, a, max(b, a + 1), o, rnd, k, n - (e - s), ref if k == "SNV" else "", alt if k == "SNV" else ""))
    print("hap", h, "edits", sum(1 for r in rows if r[0] == h), flush=True)

# check against the final sequence
for h in (1, 2):
    fa = pysam.FastaFile(str(REL / f"assembly/KOREF1_HAP{h}.fa.gz")); n = ok = 0; byo = Counter(); oko = Counter(); seq = {}
    spans = defaultdict(list)      # final-coordinate spans of every edit, to find SNVs that a later step edited again (SNV, indel, SV or contig over the base)
    for r in rows:
        if r[0] == h: spans[r[1]].append((r[2], r[3], r[4]))
    spans = {c: np.array(v) for c, v in spans.items()}
    def redone(r):
        v = spans[r[1]]
        return bool(((v[:, 2] > r[4]) & (v[:, 0] <= r[2]) & (v[:, 1] > r[2])).any())
    nre = 0
    for r in rows:
        if r[0] == h and r[6] == "SNV" and len(r[9]) == 1:
            if redone(r): nre += 1; continue
            n += 1; byo[r[4]] += 1
            if r[1] not in seq: seq[r[1]] = fa.fetch(r[1]).upper()
            if seq[r[1]][r[2]] == r[9].upper(): ok += 1; oko[r[4]] += 1
    del seq
    print(f"hap{h}: {nre} SNV edits were edited again by a later step; of the other {n}, {ok} show ALT in the final sequence ({ok / n * 100:.2f}%)", {o: f"{oko[o] / byo[o] * 100:.1f}" for o in sorted(byo)})

# net corrections: an edit counts if no later step edited the same bases again, and an SNV is dropped if it only restored the base that an
# earlier SNV at the same position had replaced (A>T then T>A). These are the differences between the assembly before polishing and the final one.
NET = set(); nrev = 0
for h in (1, 2):
    byc = defaultdict(list)
    for i, r in enumerate(rows):
        if r[0] == h: byc[r[1]].append(i)
    for c, idx in byc.items():
        v = np.array([(rows[i][2], rows[i][3], rows[i][4]) for i in idx]); first = {}
        for i in sorted(idx, key=lambda i: rows[i][4]):
            if rows[i][6] == "SNV": first.setdefault(rows[i][2], rows[i][8])
        for j, i in enumerate(idx):
            r = rows[i]
            if ((v[:, 2] > r[4]) & (v[:, 0] < r[3]) & (v[:, 1] > r[2])).any(): continue
            if r[6] == "SNV" and first.get(r[2], r[8]).upper() == r[9].upper() and first[r[2]] != r[8]: nrev += 1; continue
            NET.add(i)
    print(f"hap{h}: {sum(1 for i in NET if rows[i][0] == h)} net corrections of {sum(1 for r in rows if r[0] == h)} edits", flush=True)
print("SNVs that restored an earlier base:", nrev)
with gzip.open(RES / "edits_on_final.tsv.gz", "wt") as f:
    f.write("haplotype\tchrom\tstart\tend\tstep_order\tround\tkind\tlength_change\tref\talt\tnet_correction\n")
    for i in sorted(range(len(rows)), key=lambda i: (rows[i][0], rows[i][1], rows[i][2])):
        r = rows[i]; f.write("\t".join(map(str, ("paternal" if r[0] == 1 else "maternal",) + r[1:] + (int(i in NET),))) + "\n")

# ---- functional context
def ivals(it):
    d = defaultdict(list)
    for c, s, e in it: d[c].append((s, e))
    m = {}
    for c, v in d.items():
        v.sort(); out = []
        for s, e in v:
            if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
            else: out.append([s, e])
        m[c] = (np.array([x[0] for x in out]), np.array([x[1] for x in out]))
    return m
def hit(m, c, s, e):
    if c not in m: return False
    st, en = m[c]; i = bisect_right(st, e - 1) - 1
    return i >= 0 and en[i] > s
def size(m): return sum(int((en - st).sum()) for st, en in m.values())
def sub(a, b):      # a minus b, merged intervals
    out = []
    for c, (st, en) in a.items():
        bs, be = b.get(c, (np.array([], int), np.array([], int)))
        for s, e in zip(st, en):
            cur = s; j = max(bisect_right(be, s) - 0, 0)      # b intervals are merged and sorted: first with end > s
            while j < len(bs) and bs[j] < e:
                if bs[j] > cur: out.append((c, cur, int(bs[j])))
                cur = max(cur, int(be[j])); j += 1
            if cur < e: out.append((c, cur, e))
    return ivals(out)

summary, genes = [], []
for h in (1, 2):
    L = {l.split()[0]: int(l.split()[1]) for l in open(REL / f"assembly/KOREF1_HAP{h}.fa.gz.fai")}; G = sum(L.values())
    cds, utr, exon, tx, tss, gname = [], [], [], [], [], {}
    pc_tx = set()
    with gzip.open(REL / f"annotation/genes/KOREF1_HAP{h}.genes.gff3.gz", "rt") as f:
        for l in f:
            if l[0] == "#": continue
            t = l.rstrip("\n").split("\t")
            if len(t) < 9: continue
            a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x); bt = a.get("gene_type", a.get("gene_biotype", ""))
            if bt != "protein_coding": continue
            s, e = int(t[3]) - 1, int(t[4])
            if t[2] in ("transcript", "mRNA"):
                tx.append((t[0], s, e)); p = s if t[6] == "+" else e - 1; tss.append((t[0], max(0, p - 1000), p + 1000))
            elif t[2] == "CDS": cds.append((t[0], s, e)); gname[(t[0], s, e)] = a.get("gene_name", a.get("Name", "?"))
            elif t[2] in ("five_prime_UTR", "three_prime_UTR"): utr.append((t[0], s, e))
    CDS = ivals(cds); UTR = sub(ivals(utr), CDS); PRO = sub(sub(ivals(tss), CDS), UTR); TX = ivals(tx); INT = sub(sub(sub(TX, CDS), UTR), PRO)
    CC = ivals((l.split("\t")[0], int(l.split("\t")[1]), int(l.split("\t")[2])) for l in gzip.open(REL / f"annotation/ccre/KOREF1_HAP{h}.ccre.bed.gz", "rt"))
    CGI = ivals((l.split("\t")[0], int(l.split("\t")[1]), int(l.split("\t")[2])) for l in gzip.open(REL / f"annotation/cpg_islands/KOREF1_HAP{h}.cpg_islands.bed.gz", "rt"))
    cl = [("CDS", CDS), ("UTR", UTR), ("Promoter (TSS ±1 kb)", PRO), ("Intron", INT)]
    bp = {k: size(m) for k, m in cl}; bp["Intergenic"] = G - sum(bp.values())
    cnt = {k: Counter() for k in list(bp) + ["cCRE", "CpG island"]}; tot = Counter()
    cg = {}      # CDS name lookup: by merged CDS interval -> gene names
    cdsname = defaultdict(list)
    for (c, s, e), g in gname.items(): cdsname[c].append((s, e, g))
    for c in cdsname: cdsname[c].sort()
    fs = defaultdict(Counter)
    for i, r in enumerate(rows):
        if r[0] != h or i not in NET: continue
        c, s, e, k = r[1], r[2], r[3], r[6]; tot[k] += 1
        cat = next((n for n, m in cl if hit(m, c, s, e)), "Intergenic"); cnt[cat][k] += 1
        if hit(CC, c, s, e): cnt["cCRE"][k] += 1
        if hit(CGI, c, s, e): cnt["CpG island"][k] += 1
        if cat == "CDS":
            v = cdsname[c]; i = bisect_right(v, (s, float("inf"), "")) ; names = {g for a, b, g in v[max(0, i - 200):i] if b > s and a < e}
            for g in names: fs[g][k] += 1; fs[g]["frameshift"] += (k in ("indel", "SV") and r[7] % 3 != 0)
    bp["cCRE"] = size(CC); bp["CpG island"] = size(CGI); n = sum(tot.values())
    for k in list(cnt):
        m = sum(cnt[k].values()); exp = bp[k] / G * n
        summary.append(dict(haplotype="paternal" if h == 1 else "maternal", element=k, bp=bp[k], pct_sequence=round(bp[k] / G * 100, 3), edits=m, SNV=cnt[k]["SNV"], indel=cnt[k]["indel"], SV=cnt[k]["SV"], contig=cnt[k]["contig"],
                            expected=round(exp, 1), obs_exp=round(m / exp, 3) if exp else ""))
    for g, c in fs.items(): genes.append(dict(haplotype="paternal" if h == 1 else "maternal", gene=g, edits=sum(v for k, v in c.items() if k != "frameshift"), SNV=c["SNV"], indel=c["indel"], SV=c["SV"], contig=c["contig"], frameshift_indels=c["frameshift"]))
    print(h, {s["element"]: (s["edits"], s["obs_exp"]) for s in summary if s["haplotype"] == ("paternal" if h == 1 else "maternal")})
for fn, data in (("edits_functional_summary.tsv", summary), ("edits_cds_genes.tsv", sorted(genes, key=lambda x: (x["haplotype"], -x["edits"])))):
    with open(RES / fn, "w") as f: w = csv.DictWriter(f, data[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(data)
# edits per 1-Mb bin, for the ideogram
with open(RES / "edits_per_mb.tsv", "w") as f:
    f.write("haplotype\tchrom\tbin_start_mb\tSNV\tindel\tSV\tcontig\n"); b = defaultdict(Counter)
    for i in NET: r = rows[i]; b[(r[0], r[1], r[2] // 1_000_000)][r[6]] += 1
    for (h, c, i), v in sorted(b.items()): f.write(f"{'paternal' if h == 1 else 'maternal'}\t{c}\t{i}\t{v['SNV']}\t{v['indel']}\t{v['SV']}\t{v['contig']}\n")
