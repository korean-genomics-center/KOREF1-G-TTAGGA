#!/usr/bin/env python3
"""
06_lift_ngaps.py - where in KOREF1-G-TTAGGA were the N-gaps of KOREF-S1 v2.1 filled?

For every N-run in the KOREF-S1 v2.1 query sequence that was actually aligned (the per-chromosome FASTA named in
the SAM @PG line, reverse-complemented copy where one was used), find the flanking anchors in KOREF1-G-TTAGGA.
Anchor = exact-match ('=') CIGAR run >= ANCHOR bp. Alignments = SyRI syntenic/inverted blocks (SYNAL, INVAL) only.

status
  within   : one alignment spans the N-run; filled interval = reference between the two nearest anchors
  between  : N-run lies between two consecutive, same-strand, reference-ordered blocks; filled interval = reference
             between the nearest anchors of these blocks
  overlap  : as above but the flanks overlap/abut on the reference (no sequence was missing); interval = the junction
  bracketed: nearest blocks conflict in strand or order; interval between the nearest anchors of the collinear
             (SYNAL) backbone, so the position is approximate
  terminal : N-run lies outside the outermost syntenic block of the chromosome; not placed
  unplaced : flanks > MAXSPAN apart or overlapping by > 1 Mb

Runs < 100 bp (isolated ambiguous bases) are counted but not lifted.
Output: results/tables/ngaps_lifted.tsv (one row per N-run and haplotype)
"""
import re, sys, glob
from bisect import bisect_left, bisect_right
from multiprocessing import Pool
import pandas as pd

ROOT = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses"
S11, A = f"{ROOT}/11_KOREF_S1_Comparison", f"{ROOT}/25_KOREFS1_Gap_Stratification"
ANCHOR, MINGAP, MAXSPAN = 100, 100, 40_000_000
CIG = re.compile(r"(\d+)([=XIDSHMN])")


def read_fa(p):
    return "".join(l.strip() for l in open(p) if l[0] != ">").upper()


def blocks(hap, c):
    """SyRI syntenic / inverted alignment blocks, as a set of (ref start, ref end), 1-based."""
    s = {}
    for l in open(f"{S11}/perchr/{hap}/syri/{c}/koref1_vs_korefsv1_{hap}_{c}_syri.out"):
        p = l.rstrip("\n").split("\t")
        if p[10] in ("SYNAL", "INVAL"):
            s[(int(p[1]), int(p[2]))] = p[10]
    return s


def parse(sam, keep, qlen):
    """list of dict(q0,q1,r0,r1,strand, anchors=[(qs,qe,rs,re)...] in query order), query coords on the FASTA strand"""
    out = []
    for l in open(sam):
        if l[0] == "@":
            continue
        f = l.split("\t", 6)
        flag, pos = int(f[1]), int(f[3])
        if flag & 4 or f[5] == "*":
            continue
        ops = [(int(n), o) for n, o in CIG.findall(f[5])]
        r, q, anc = pos - 1, 0, []
        if ops[0][1] in "SH":
            q = ops[0][0]
        q0 = q
        for n, o in ops:
            if o in "=XM":
                if o == "=" and n >= ANCHOR:
                    anc.append((q, q + n, r, r + n))
                q += n; r += n
            elif o == "I":
                q += n
            elif o in "DN":
                r += n
        if (pos, r) not in keep or not anc:
            continue
        rev = bool(flag & 16)
        if rev:
            anc = [(qlen - b, qlen - a, rs, re_) for a, b, rs, re_ in anc][::-1]
            q0, q = qlen - q, qlen - q0
        out.append(dict(q0=q0, q1=q, r0=pos - 1, r1=r, rev=rev, syn=keep[(pos, r)] == "SYNAL", anc=anc,
                        qs=[a[0] for a in anc], qe=[a[1] for a in anc]))
    return out


def left(a, g):   # last anchor ending at or before g
    i = bisect_right(a["qe"], g) - 1
    return a["anc"][i] if i >= 0 else None


def right(a, g):  # first anchor starting at or after g
    i = bisect_left(a["qs"], g)
    return a["anc"][i] if i < len(a["anc"]) else None


def span(L, R, rev):
    """reference interval between query-left anchor L and query-right anchor R (signed length)"""
    return (R[3], L[2]) if rev else (L[3], R[2])


def job(x):
    hap, c, sam = x
    with open(sam) as fh:
        for l in fh:
            if l.startswith("@PG"):
                qfa = [t for t in l.split() if t.endswith(".fa")][1]
                break
    rc = qfa.endswith(".rc.fa")
    par = "pat" if hap == "hap1" else "mat"
    fa = f"{S11}/perchr/{hap}/alignment/{c}/{c}.rc.fa" if rc else f"{S11}/koref_s1_perchr/{par}/{c}.fa"
    seq = read_fa(fa)
    al = parse(sam, blocks(hap, c), len(seq))
    rows = []
    for m in re.finditer("N+", seq):
        s, e = m.span()
        r = dict(hap=hap, chrom=c, q_start=s, q_end=e, q_rc=rc, N_bp=e - s, status="short", r_start=None, r_end=None,
                 left_dist=None, right_dist=None)
        rows.append(r)
        if e - s < MINGAP:
            continue
        r["status"] = "unplaced"
        cand = []
        for a in al:
            if a["q0"] < s and a["q1"] > e:
                L, R = left(a, s), right(a, e)
                if L and R:
                    cand.append((R[0] - L[1], "within", L, R, a["rev"]))
        if not cand:
            ls = [(s - left(a, s)[1], i) for i, a in enumerate(al) if left(a, s)]
            rs = [(right(a, e)[0] - e, i) for i, a in enumerate(al) if right(a, e)]
            if ls and rs:
                dl, i = min(ls); dr, j = min(rs)
                if al[i]["rev"] == al[j]["rev"]:
                    L, R = left(al[i], s), right(al[j], e)
                    cand.append((R[0] - L[1], "between", L, R, al[i]["rev"]))
        ok = False
        if cand:
            _, st, L, R, rev = min(cand, key=lambda t: t[0])
            a, b = span(L, R, rev)
            ok = -1_000_000 <= b - a <= MAXSPAN
        if not ok:  # fall back to the collinear (SYNAL, forward) backbone
            rev = False
            sy = [x for x in al if x["syn"] and not x["rev"]]
            ls = [left(x, s) for x in sy if left(x, s)]
            rs = [right(x, e) for x in sy if right(x, e)]
            L = max(ls, key=lambda t: t[1]) if ls else None
            R = min(rs, key=lambda t: t[0]) if rs else None
            if not (L and R):
                r["status"] = "terminal"
                continue
            st = "bracketed"
            a, b = span(L, R, rev)
            if b - a > MAXSPAN or b - a < -1_000_000:
                continue
        if b <= a:
            st, a, b = "overlap", b, a
        r.update(status=st, r_start=a, r_end=b, left_dist=s - L[1], right_dist=R[0] - e)
    return rows


if __name__ == "__main__":
    js = [(h, f.split("/")[-2], f) for h in ("hap1", "hap2") for f in sorted(glob.glob(f"{S11}/perchr/{h}/alignment/*/*.sam"))]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as p:
        res = [r for rr in p.imap_unordered(job, js) for r in rr]
    d = pd.DataFrame(res)
    for k in ("r_start", "r_end", "left_dist", "right_dist"):
        d[k] = d[k].astype("Int64")
    d["ci"] = d.chrom.str[3:].map(lambda v: int(v) if v.isdigit() else 23)
    d = d.sort_values(["hap", "ci", "q_start"]).drop(columns="ci")
    d.to_csv(f"{A}/results/tables/ngaps_lifted.tsv", sep="\t", index=False)
    print(d.groupby(["hap", "status"]).agg(n=("N_bp", "size"), N_bp=("N_bp", "sum")))
    k = d[d.status.isin(["within", "between", "bracketed"])].copy(); k["fill"] = k.r_end - k.r_start
    print(k.groupby(["hap", "status"]).fill.describe().to_string())
    print(k.sort_values("fill").tail(25).to_string())
