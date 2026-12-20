#!/usr/bin/env python3
"""09_lift_to_final.py - lift gap-closed intervals (07) to the final assembly through the whole-genome alignment (08).

For each haplotype the gap-closed FASTA (query) was aligned to FinalASM...hapN.Reordered (target) with
minimap2 -x asm5 -c --cs. The two anchors of every interval (last base before, first base after) are projected
base-by-base through the cs string of the longest alignment on the same chromosome that covers the anchor
(primary alignments first). An anchor that falls in an inserted / deleted stretch is moved to the nearest aligned
base. An anchor in an unaligned stretch is extrapolated from the nearest alignment block on its own side
(<= 20 kb; reported as approx(<distance>bp)). Output: work/final_intervals.tsv
"""
import csv, re
from pathlib import Path
from collections import defaultdict

L = str(Path(__file__).resolve().parents[1])
W = f"{L}/work"
MAX_EXTRAP = 20000
CS = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[=+\-][A-Za-z]+|~[a-z]{2}[0-9]+[a-z]{2})")

iv = list(csv.DictReader(open(f"{W}/gapclosed_intervals.tsv"), delimiter="\t"))
need = defaultdict(list)  # (hap, chrom) -> [query positions]
for r in iv:
    a, b = int(r["gc_start0"]), int(r["gc_end"])
    need[(r["hap"], r["chrom"])] += [a - 1, b]


def load_paf(hap):
    al = defaultdict(list)
    for l in open(f"{W}/liftover/gapclosed_vs_final.{hap}.paf"):
        p = l.rstrip("\n").split("\t")
        if p[0] != p[5] or (hap, p[0]) not in need:
            continue
        tags = {t[:2]: t[5:] for t in p[12:]}
        al[p[0]].append(dict(qlen=int(p[1]), qs=int(p[2]), qe=int(p[3]), strand=p[4], tlen=int(p[6]),
                             ts=int(p[7]), te=int(p[8]), alen=int(p[10]), tp=tags.get("tp", ""), cs=tags.get("cs", "")))
    return al


def project(a, x):
    """target position aligned to query base x (nearest aligned base if x is in an indel)"""
    if a["strand"] == "+":
        q, t = a["qs"], a["ts"]
        for op in CS.findall(a["cs"]):
            if op[0] == ":":
                n = int(op[1:])
                if q <= x < q + n:
                    return t + (x - q)
                q += n; t += n
            elif op[0] == "*":
                if q == x:
                    return t
                q += 1; t += 1
            elif op[0] == "+":          # bases in query only
                n = len(op) - 1
                if q <= x < q + n:
                    return t
                q += n
            elif op[0] == "-":          # bases in target only
                t += len(op) - 1
        return None
    # minus strand: the cs string runs along the target; query runs from qe-1 down to qs
    q, t = a["qe"] - 1, a["ts"]
    for op in CS.findall(a["cs"]):
        if op[0] == ":":
            n = int(op[1:])
            if q - n < x <= q:
                return t + (q - x)
            q -= n; t += n
        elif op[0] == "*":
            if q == x:
                return t
            q -= 1; t += 1
        elif op[0] == "+":
            n = len(op) - 1
            if q - n < x <= q:
                return t
            q -= n
        elif op[0] == "-":
            t += len(op) - 1
    return None


res = {}
for hap in ("hap1", "hap2"):
    al = load_paf(hap)
    for r in iv:
        if r["hap"] != hap:
            continue
        c = r["chrom"]
        a, b = int(r["gc_start0"]), int(r["gc_end"])
        qlen = al[c][0]["qlen"] if al[c] else None
        out = {}
        for side, x in (("L", a - 1), ("R", b)):
            if x < 0 or (qlen is not None and x >= qlen):
                out[side] = ("chrom_end", None, "")
                continue
            cov = [h for h in al[c] if h["qs"] <= x < h["qe"]]
            cov.sort(key=lambda h: (h["tp"] != "P", -h["alen"]))
            if not cov:
                # anchor inside an unaligned stretch (polishing replaced the sequence, or satellite): extrapolate
                # from the nearest alignment block on the gap side's outer flank (left anchor: block ending before
                # it; right anchor: block starting after it), at most MAX_EXTRAP bp away
                if side == "L":
                    bl = [h for h in al[c] if h["qe"] <= x and x - h["qe"] < MAX_EXTRAP and h["strand"] == "+"]
                    bl.sort(key=lambda h: (x - h["qe"], h["tp"] != "P"))
                    if bl:
                        h = bl[0]; d = x - (h["qe"] - 1)
                        out[side] = (f"approx({d}bp)", project(h, h["qe"] - 1) + d, "+"); continue
                else:
                    bl = [h for h in al[c] if h["qs"] > x and h["qs"] - x < MAX_EXTRAP and h["strand"] == "+"]
                    bl.sort(key=lambda h: (h["qs"] - x, h["tp"] != "P"))
                    if bl:
                        h = bl[0]; d = h["qs"] - x
                        out[side] = (f"approx({d}bp)", project(h, h["qs"]) - d, "+"); continue
                out[side] = ("unaligned", None, "")
                continue
            h = cov[0]
            out[side] = ("ok" if h["tp"] == "P" else f"tp_{h['tp']}", project(h, x), h["strand"])
        tl = al[c][0]["tlen"] if al[c] else None
        sL, pL, stL = out["L"]; sR, pR, stR = out["R"]
        if sL == "chrom_end":
            pL = -1 if stR in ("+", "") else tl
        if sR == "chrom_end":
            pR = tl if stL in ("+", "") else -1
        note = f"L:{sL} R:{sR}"
        if pL is None or pR is None:
            res[r["gap_id"]] = dict(final_start0="", final_end="", final_len="", lift_note=note)
            continue
        strand = stL or stR
        s, e = (pL + 1, pR) if strand == "+" else (pR + 1, pL)
        s, e = max(0, s), min(tl, e)
        if e < s:      # zero-length join next to a small polishing deletion
            e = s
        res[r["gap_id"]] = dict(final_start0=s, final_end=e, final_len=e - s, lift_note=note + f" strand:{strand}")

with open(f"{W}/final_intervals.tsv", "w") as fh:
    fh.write("gap_id\thap\tchrom\tgc_start0\tgc_end\tgc_len\tfinal_start0\tfinal_end\tfinal_len\tlift_note\n")
    for r in iv:
        x = res[r["gap_id"]]
        fh.write("\t".join(str(v) for v in list(r.values()) + list(x.values())) + "\n")
print("lifted", sum(1 for x in res.values() if x["final_len"] != ""), "of", len(res))
