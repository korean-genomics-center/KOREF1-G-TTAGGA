#!/usr/bin/env python3
"""Tables for 28_QV_RawReads_k21_k31 (raw-read Merqury QV, k21 and k31, final assembly and every polishing stage).

Input: work/qv/k{21,31}/{point_counts.tsv, final_merqury/<set>/final.<set>.{qv,completeness.stats}, diagnostics/},
analysis 23 tables (processed reads) for the comparison. Hap1 = paternal, hap2 = maternal (as in analysis 23).
QV = -10 log10(1 - (1 - e/t)^(1/k)) (Merqury 1.4.1); diploid sums e and t over hap1 and hap2.
Output: results/tables/*.tsv. Run: python3 scripts/03_summarize.py
"""
import csv
import math
import os
from collections import defaultdict

A = '/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31'
A23 = os.path.dirname(A) + '/23_QV_Hybrid_k31/results/tables'
W = f'{A}/work/qv'
OUT = f'{A}/results/tables'
SETS = ['hifi', 'illumina', 'hybrid_gt1', 'hybrid_all']
KS = [31, 21]
HAP = {'hap1': 'hap1_paternal', 'hap2': 'hap2_maternal', 'both': 'diploid'}
NAME23 = {'hifi': 'HiFi', 'illumina': 'Illumina', 'hybrid_gt1': 'Hybrid_Illumina+HiFi'}


def qv(e, t, k):
    return math.inf if e == 0 else -10 * math.log10(1 - (1 - e / t) ** (1 / k))


def f4(x):
    return 'inf' if x == math.inf else f'{x:.4f}'


def write(name, header, rows):
    with open(f'{OUT}/{name}', 'w') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    agg, dist, stages = {}, {}, None
    for k in KS:
        assert os.path.exists(f'{W}/k{k}/DONE'), k
        a = defaultdict(lambda: [0, 0])
        dd = defaultdict(int)
        rows = list(csv.DictReader(open(f'{W}/k{k}/point_counts.tsv'), delimiter='\t'))
        stages = list(dict.fromkeys(r['stage'] for r in rows))
        for r in rows:
            for h in (r['haplotype'], 'both'):
                a[(r['stage'], r['read_set'], h)][0] += int(r['error_kmers'])
                a[(r['stage'], r['read_set'], h)][1] += int(r['total_kmers'])
            dd[(r['stage'], r['read_set'], r['haplotype'])] = int(r['error_kmers_distinct'])
        agg[k], dist[k] = a, dd
    fin = stages[-1]

    # 1 final matrix + validation against merqury.sh + completeness
    mat, val = [], []
    for k in KS:
        for s in SETS:
            d = f'{W}/k{k}/final_merqury/{s}'
            mq = {}
            for line in open(f'{d}/final.{s}.qv'):
                f = line.split('\t')
                mq[{'final.hap1': 'hap1', 'final.hap2': 'hap2', 'Both': 'both'}[f[0]]] = (int(f[1]), int(f[2]), float(f[3]))
            cp = {}
            for line in open(f'{d}/final.{s}.completeness.stats'):
                f = line.rstrip('\n').split('\t')
                cp[{'final.hap1': 'hap1', 'final.hap2': 'hap2', 'both': 'both'}[f[0]]] = (f[2], f[3], f[4])
            for h in ('hap1', 'hap2', 'both'):
                e, t = agg[k][(fin, s, h)]
                mat.append([s, k, HAP[h], f4(qv(e, t, k)), e, t, cp[h][2], cp[h][0], cp[h][1]])
                val.append([s, k, HAP[h], e, mq[h][0], t, mq[h][1], f4(qv(e, t, k)), f'{mq[h][2]:.4f}',
                            'PASS (identical counts)' if (e, t) == mq[h][:2] else 'FAIL'])
    write('qv_matrix.tsv', ['read_set', 'k', 'haplotype', 'QV', 'error_kmers', 'total_asm_kmers', 'completeness_pct',
                            'solid_kmers_in_asm', 'solid_read_kmers'], mat)
    write('validation_fast_vs_merqury.tsv', ['read_set', 'k', 'haplotype', 'error_fast', 'error_merqury', 'total_fast',
                                             'total_merqury', 'QV_fast', 'QV_merqury', 'result'], val)

    # 2 per stage QV (all sets, both k) with change from the previous stage
    st = []
    for i, p in enumerate(stages):
        for h in ('both', 'hap1', 'hap2'):
            row = [i, p, HAP[h]]
            for k in KS:
                for s in SETS:
                    e, t = agg[k][(p, s, h)]
                    row += [f4(qv(e, t, k)), e]
            for k in KS:
                for s in SETS:
                    if i == 0:
                        row += ['NA', 'NA']
                    else:
                        e, t = agg[k][(p, s, h)]
                        e0, t0 = agg[k][(stages[i - 1], s, h)]
                        row += [f'{qv(e, t, k) - qv(e0, t0, k):+.4f}', e - e0]
            st.append(row)
    hdr = ['order', 'stage', 'haplotype']
    hdr += [f'{c}_{s}_k{k}' for k in KS for s in SETS for c in ('QV', 'err')]
    hdr += [f'{c}_{s}_k{k}' for k in KS for s in SETS for c in ('d_QV', 'd_err')]
    write('qv_by_polishing_stage.tsv', hdr, st)

    # 3 over-correction check: direction of error-k-mer change (hifi vs illumina, same k), any QV decrease,
    #   k-mers unsupported by both platforms (distinct hybrid_all errors), illumina-absent k-mers new / removed per step
    oc = []
    for k in KS:
        new = {(r['stage'], r['haplotype']): r for r in csv.DictReader(open(f'{W}/k{k}/diagnostics/step_new_illumina_absent.tsv'), delimiter='\t')}
        for h in ('hap1', 'hap2'):
            for i, p in enumerate(stages):
                both_abs = dist[k][(p, 'hybrid_all', h)]
                if i == 0:
                    oc.append([k, HAP[h], p, both_abs, 'NA', 'NA', 'NA', 'NA', 'NA', 'NA', 'NA', 'NA'])
                    continue
                q0 = stages[i - 1]
                dh = agg[k][(p, 'hifi', h)][0] - agg[k][(q0, 'hifi', h)][0]
                di = agg[k][(p, 'illumina', h)][0] - agg[k][(q0, 'illumina', h)][0]
                sg = (dh > 0) - (dh < 0), (di > 0) - (di < 0)
                direction = 'both_unchanged' if sg == (0, 0) else 'same' if sg[0] == sg[1] else ('opposite' if sg[0] * sg[1] < 0 else 'one_unchanged')
                dec = [s for s in SETS if qv(*agg[k][(p, s, h)], k) < qv(*agg[k][(q0, s, h)], k) - 1e-9]
                n = new[(p, h)]
                oc.append([k, HAP[h], p, both_abs, dh, di, direction, ','.join(dec) or 'none',
                           n['illumina_absent_new'], n['new_also_hifi_absent'], n['illumina_absent_removed'], n['removed_hifi_absent']])
    write('overcorrection_check.tsv', ['k', 'haplotype', 'stage', 'both_platform_absent_distinct', 'd_err_hifi', 'd_err_illumina',
                                        'hifi_vs_illumina_direction', 'read_sets_with_QV_decrease', 'illumina_absent_introduced',
                                        'introduced_also_hifi_absent', 'illumina_absent_removed', 'removed_also_hifi_absent'], oc)

    # 4 absent-k-mer diagnostics on the final assembly (hap1 + hap2)
    dg = []
    for k in KS:
        sz = {r[0]: int(r[1]) for r in csv.reader(open(f'{W}/k{k}/diagnostics/sizes.tsv'), delimiter='\t') if r[0] != 'set'}
        hist = {}
        for line in open(f'{W}/k{k}/diagnostics/hybrid_gt1_absent_in_hifi.hifi_count.hist'):
            c, n = line.split()
            hist[int(c)] = int(n)
        ih = {}
        for line in open(f'{W}/k{k}/diagnostics/illumina_absent_in_hifi.hifi_count.hist'):
            c, n = line.split()
            ih[int(c)] = int(n)
        tot = sum(ih.values())
        cum, med = 0, 'NA'
        for c in sorted(ih):
            cum += ih[c]
            if cum >= tot / 2:
                med = c
                break
        dg.append([k, sz['illumina_absent'], sz['illumina_absent_in_hifi'], f"{100 * sz['illumina_absent_in_hifi'] / sz['illumina_absent']:.2f}", med,
                   sz['hybrid_gt1_absent'], hist.get(1, 0), f"{100 * hist.get(1, 0) / sz['hybrid_gt1_absent']:.2f}",
                   sz['hybrid_gt1_absent'] - sz['hybrid_gt1_absent_in_hifi']])
    write('absent_kmer_diagnostics.tsv', ['k', 'illumina_absent_distinct', 'of_which_in_hifi_reads', 'pct_in_hifi', 'median_hifi_count',
                                          'hybrid_gt1_absent_distinct', 'of_which_in_exactly_1_hifi_read', 'pct_single_hifi',
                                          'absent_from_all_reads'], dg)

    # 5 comparison with analysis 23 (processed reads)
    old = {(r['kmer_db'], r['k'], r['haplotype']): r for r in csv.DictReader(open(f'{A23}/qv_matrix.tsv'), delimiter='\t')}
    cmp_ = []
    for s in ('hybrid_gt1', 'hifi', 'illumina'):
        for k in KS:
            for h in ('hap1', 'hap2', 'both'):
                o = old.get((NAME23[s], str(k), HAP[h]))
                new_q = qv(*agg[k][(fin, s, h)], k)
                if o is None:
                    cmp_.append([s, k, HAP[h], 'NA', f4(new_q), 'NA'])
                else:
                    cmp_.append([s, k, HAP[h], f"{float(o['QV']):.4f}", f4(new_q), f"{new_q - float(o['QV']):+.4f}"])
    write('comparison_to_analysis23_processed_reads.tsv', ['read_set', 'k', 'haplotype', 'QV_processed_reads_analysis23',
                                                           'QV_raw_reads_this_analysis', 'raw_minus_processed'], cmp_)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
