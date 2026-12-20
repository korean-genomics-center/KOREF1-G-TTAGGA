"""Parse 07 T2T PAFs: is the PRKRA retrocopy (intronless 942 bp) present?

Retrocopy PRESENT  = an alignment covering >=80% of the query at >=90% identity
                     with a COMPACT target span (tspan <= 1.3x qspan) -> intronless.
Parent-only        = only fragmented exon blocks / span-inflated alignments
                     (the multi-exon PRKRA parent on chr2 is in every genome).
"""
from __future__ import annotations
from collections import defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / '07_other_t2t'
ORDER = ['KOREF1_hap1', 'KOREF1_hap2', 'CN1_pat', 'CN1_mat', 'YAO_pat',
         'YAO_mat', 'HG002_pat', 'HG002_mat', 'I002C_pat', 'I002C_mat']


def best_colinear(paf: Path):
    if not paf.exists():
        return None
    recs = []
    qlen = None
    for line in paf.open():
        f = line.rstrip('\n').split('\t')
        if len(f) < 12:
            continue
        qlen = int(f[1])
        qs, qe = int(f[2]), int(f[3])
        tchrom, ts, te = f[5], int(f[7]), int(f[8])
        nm, bl = int(f[9]), int(f[10])
        recs.append((qs, qe, tchrom, ts, te, nm, bl))
    if not recs:
        return {'qlen': 0, 'n': 0, 'retro': None, 'union_cov': 0.0}
    # colinear retrocopy candidate
    retro = None
    for qs, qe, tchrom, ts, te, nm, bl in recs:
        qspan = qe - qs
        tspan = te - ts
        qcov = qspan / qlen
        ident = nm / bl if bl else 0
        compact = tspan / qspan if qspan else 9
        if qcov >= 0.80 and ident >= 0.90 and compact <= 1.3:
            cand = {'cov': round(qcov, 2), 'id': round(ident, 2),
                    'locus': f'{tchrom}:{ts}-{te}', 'compact': round(compact, 2)}
            if retro is None or cand['cov'] > retro['cov']:
                retro = cand
    # union coverage (parent signal: how much of query matches anything)
    iv = sorted((r[0], r[1]) for r in recs)
    tot = 0; cs = ce = None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce:
            ce = max(ce, e)
        else:
            tot += ce - cs; cs, ce = s, e
    if cs is not None:
        tot += ce - cs
    return {'qlen': qlen, 'n': len(recs), 'retro': retro,
            'union_cov': round(tot / qlen, 2)}


def main():
    print(f"{'assembly':14s}{'retrocopy?':12s}{'cov/id':10s}{'locus':28s}"
          f"{'nblk':5s}{'union_cov':9s}")
    shared = 0
    for name in ORDER:
        r = best_colinear(OUT / f'{name}.paf')
        if r is None:
            print(f'{name:14s}{"NO_PAF":12s}'); continue
        if r['retro']:
            tag = 'PRESENT'
            cv = f"{r['retro']['cov']}/{r['retro']['id']}"
            loc = r['retro']['locus']
            if name not in ('KOREF1_hap1', 'KOREF1_hap2'):
                shared += 1
        else:
            tag = 'parent_only'
            cv = '-'; loc = f"(frag; union {r['union_cov']})"
        print(f"{name:14s}{tag:12s}{cv:10s}{loc:28s}{r['n']:<5}{r['union_cov']}")
    print(f"\nOther-T2T haplotypes with the intronless retrocopy: {shared}/8")


if __name__ == '__main__':
    main()
