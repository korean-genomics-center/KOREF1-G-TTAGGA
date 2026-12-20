"""Step 06 — sensitive short-seq recheck of the novel-candidate buckets.

asm20 (k19/w10) cannot place short (<~150 bp) regions and therefore over-calls
them `koref1_specific_unmapped`. We re-map the two candidate buckets
(`koref1_specific_unmapped` + `unannotated_locus`) with small k/w (-k11 -w5) to
separate genuine absence from a length artefact, then correct transfer_status.

Per candidate, for each reference: union query-coverage + match-weighted
identity of the best target chrom; intersect mapped blocks with reference genes.

Corrected transfer_status:
  rediscovered_pcg / rediscovered_noncoding   present (cov>=0.5,id>=0.90) & gene overlap
  unannotated_locus                           present, intergenic
  present_divergent                           cov>=0.5 & 0.70<=id<0.90 (NEW status)
  koref1_specific_unmapped                    cov<0.5 in both refs (genuine)

Original asm20 status is preserved in `transfer_status_asm20`; sensitive metrics
in `sens_*` columns. Rescued genes get assigned_* filled from the sensitive hit.
Rewrites 03_final/ulc_ortholog_annotation.tsv (+ summary, + change log).
"""
from __future__ import annotations
import bisect
import csv
import subprocess
import sys
from collections import defaultdict, Counter
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

# Only the "did not map at all" bucket needs a sensitive presence recheck.
# unannotated_locus genes already mapped under asm20 (present, intergenic), so
# they are left unchanged — this keeps the recheck small (64 vs 220).
CAND_STATUS = {'koref1_specific_unmapped'}


def load_ref_genes(path: Path):
    by_chrom = defaultdict(list)
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            by_chrom[row['chrom']].append((
                int(row['start']), int(row['end']),
                row['gene_name'], row['biotype'], row['ref_gene_id']))
    index = {}
    for chrom, recs in by_chrom.items():
        recs.sort(key=lambda x: x[0])
        index[chrom] = ([x[0] for x in recs], recs)
    return index


def union_len(intervals):
    iv = sorted(intervals); tot = 0; cs = ce = None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1; cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def genes_overlapping(index, chrom, blocks):
    if chrom not in index:
        return None
    starts, recs = index[chrom]
    tally = {}
    for (s, e) in blocks:
        i = bisect.bisect_right(starts, e) - 1
        while i >= 0:
            gs, ge, gn, bt, gid = recs[i]
            if ge >= s:
                ov = min(e, ge) - max(s, gs) + 1
                if ov > 0:
                    k = (gid, gn)
                    if k in tally:
                        tally[k][3] += ov
                    else:
                        tally[k] = [gn, bt, gid, ov]
            if gs < s - 5_000_000:
                break
            i -= 1
    if not tally:
        return None
    return tuple(max(tally.values(), key=lambda x: x[3]))


def parse_paf(path: Path):
    recs = defaultdict(list)
    if path.exists():
        with path.open() as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) < 12:
                    continue
                recs[f[0]].append((int(f[1]), int(f[2]), int(f[3]), f[5],
                                   int(f[7]) + 1, int(f[8]), int(f[9]), int(f[10])))
    out = {}
    for q, v in recs.items():
        qlen = v[0][0]
        by_chrom = defaultdict(int)
        for x in v:
            by_chrom[x[3]] += x[6]
        chrom = max(by_chrom, key=by_chrom.get)
        sub = [x for x in v if x[3] == chrom]
        cov = union_len([(x[1], x[2]) for x in sub]) / qlen if qlen else 0.0
        nm = sum(x[6] for x in sub); al = sum(x[7] for x in sub)
        ident = nm / al if al else 0.0
        blocks = [(x[4], x[5]) for x in sub]
        out[q] = {'chrom': chrom, 'cov': round(cov, 3), 'id': round(ident, 3),
                  'blocks': blocks}
    return out


def run_mm2(ref: Path, query: Path, out_paf: Path, log: Path):
    # NOTE: no -c. With -k11/-w5 the avg minimizer occurrence is ~650, so adding
    # base-level alignment (-c) explodes memory and OOM-kills the run. PAF cols
    # 10/11 (approx nmatch/blocklen from chaining) are sufficient for cov/id.
    cmd = [str(C.MINIMAP2), '-t', '16', *C.SENS_MM2_OPTS, str(ref), str(query)]
    with out_paf.open('w') as o, log.open('w') as e:
        subprocess.run(cmd, stdout=o, stderr=e, check=True)


def main():
    rows = list(csv.DictReader(C.TRANSFER_TABLE.open(), delimiter='\t'))
    cand = [r for r in rows if r['transfer_status'] in CAND_STATUS]
    cand_ids = {f"{r['hap']}__{r['gene_id']}" for r in cand}
    print(f'candidates to recheck: {len(cand)}', flush=True)

    # subset candidate region fasta
    keep = False; n = 0
    with C.QUERY_REGION_FA.open() as fin, C.SENS_QUERY_FA.open('w') as fout:
        for line in fin:
            if line[0] == '>':
                keep = line[1:].split()[0] in cand_ids
                if keep:
                    n += 1
            if keep:
                fout.write(line)
    print(f'wrote {C.SENS_QUERY_FA} ({n} regions)', flush=True)

    print('sensitive minimap2 -> CHM13 + GRCh38 ...', flush=True)
    run_mm2(C.CHM13_FA, C.SENS_QUERY_FA, C.PAF_SENS_CHM13,
            C.LOG_DIR / 'mm2_sens_chm13.log')
    run_mm2(C.GRCH38_FA, C.SENS_QUERY_FA, C.PAF_SENS_GRCH38,
            C.LOG_DIR / 'mm2_sens_grch38.log')

    sc = parse_paf(C.PAF_SENS_CHM13)
    sg = parse_paf(C.PAF_SENS_GRCH38)
    chm13_idx = load_ref_genes(C.REFGENE_CHM13)
    grch38_idx = load_ref_genes(C.REFGENE_GRCH38)

    def ref_call(rec, idx):
        """Return (present_level, cov, id, gene, biotype, refid).
        present_level: 'present' | 'divergent' | 'no'."""
        if rec is None:
            return ('no', 0.0, 0.0, '.', '.', '.')
        cov, ident = rec['cov'], rec['id']
        gene = bio = rid = '.'
        if cov >= C.MIN_QCOV:
            ov = genes_overlapping(idx, rec['chrom'], rec['blocks'])
            if ov:
                gene, bio, rid, _ = ov
        if cov >= C.MIN_QCOV and ident >= C.SENS_PRESENT_ID:
            return ('present', cov, ident, gene, bio, rid)
        if cov >= C.MIN_QCOV and ident >= C.SENS_DIVERGENT_ID:
            return ('divergent', cov, ident, gene, bio, rid)
        return ('no', cov, ident, gene, bio, rid)

    changes = Counter()
    for r in rows:
        # default: carry asm20 status, blank sens cols
        r['transfer_status_asm20'] = r['transfer_status']
        for c in ('sens_chm13_cov', 'sens_chm13_id', 'sens_grch38_cov',
                  'sens_grch38_id', 'sens_present'):
            r[c] = '.'
        qid = f"{r['hap']}__{r['gene_id']}"
        if qid not in cand_ids:
            continue
        cc = ref_call(sc.get(qid), chm13_idx)
        gg = ref_call(sg.get(qid), grch38_idx)
        r['sens_chm13_cov'], r['sens_chm13_id'] = cc[1], cc[2]
        r['sens_grch38_cov'], r['sens_grch38_id'] = gg[1], gg[2]

        present = cc[0] == 'present' or gg[0] == 'present'
        divergent = cc[0] == 'divergent' or gg[0] == 'divergent'
        # prefer GRCh38 gene, then CHM13; prefer a protein-coding overlap
        def pick():
            opts = []
            if gg[3] != '.':
                opts.append(('GRCh38', gg[3], gg[4], gg[5]))
            if cc[3] != '.':
                opts.append(('CHM13', cc[3], cc[4], cc[5]))
            for o in opts:
                if o[2] in C.PCG_BIOTYPES:
                    return o
            return opts[0] if opts else None

        if present:
            r['sens_present'] = 'PRESENT'
            hit = pick()
            if hit and hit[2] in C.PCG_BIOTYPES:
                new = 'rediscovered_pcg'
            elif hit:
                new = 'rediscovered_noncoding'
            else:
                new = 'unannotated_locus'
            if hit and r['assigned_gene_name'] in ('.', ''):
                r['assigned_source'], r['assigned_gene_name'], \
                    r['assigned_biotype'], r['assigned_ref_gene_id'] = hit
        elif divergent:
            r['sens_present'] = 'PRESENT_DIVERGENT'
            new = 'present_divergent'
            hit = pick()
            if hit and r['assigned_gene_name'] in ('.', ''):
                r['assigned_source'], r['assigned_gene_name'], \
                    r['assigned_biotype'], r['assigned_ref_gene_id'] = hit
        else:
            r['sens_present'] = 'ABSENT'
            new = 'koref1_specific_unmapped'

        if new != r['transfer_status']:
            changes[(r['transfer_status'], new)] += 1
        r['transfer_status'] = new

    # write table back
    cols = list(rows[0].keys())
    with C.TRANSFER_TABLE.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print(f'rewrote {C.TRANSFER_TABLE}', flush=True)

    print('\n=== reclassification (asm20 -> sensitive) ===')
    for (a, b), n in changes.most_common():
        print(f'  {a:28s} -> {b:26s} {n}')

    write_summary(rows)


def write_summary(rows):
    n = len(rows)
    st = Counter(r['transfer_status'] for r in rows)
    core = [r for r in rows if r['special_group'] == 'none']
    st_core = Counter(r['transfer_status'] for r in core)
    L = []; P = L.append
    P('# ULC ortholog-annotation transfer — summary (after sensitive recheck)')
    P(f'total ULC genes: {n}')
    P('\n## transfer_status (ALL genes)')
    for k, v in st.most_common():
        P(f'  {k:28s} {v:5d}  ({100*v/n:.1f}%)')
    P(f'\n## CORE view (special_group==none; n={len(core)})')
    for k, v in st_core.most_common():
        P(f'  {k:28s} {v:5d}')
    novel = st_core['unannotated_locus'] + st_core['koref1_specific_unmapped'] \
        + st_core['present_divergent']
    P('\n## headline')
    P(f'  CORE novel-ish (special none; unannotated/specific/divergent): {novel}')
    P(f'    - unannotated_locus       : {st_core["unannotated_locus"]}')
    P(f'    - present_divergent       : {st_core["present_divergent"]}')
    P(f'    - koref1_specific_unmapped: {st_core["koref1_specific_unmapped"]}')
    C.SUMMARY.write_text('\n'.join(L) + '\n')
    print('\n' + '\n'.join(L), flush=True)


if __name__ == '__main__':
    main()
