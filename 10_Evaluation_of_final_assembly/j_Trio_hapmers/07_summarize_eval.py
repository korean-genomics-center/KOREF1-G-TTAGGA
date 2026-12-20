#!/usr/bin/env python3
"""Summarise Merqury trio evaluations (old vs new hap-mers) of the final assembly.
Usage: 07_summarize_eval.py <out_prefix> <label>=<eval_dir>:<prefix> ...
hap1 = paternal (chrY), hap2 = maternal. hapmers.count columns: asm, contig, hap1-arg(maternal) count, hap2-arg(paternal) count, size."""
import sys, glob, os, re
out = sys.argv[1]; runs = []
for a in sys.argv[2:]:
    lab, rest = a.split('=', 1); d, p = rest.rsplit(':', 1); runs.append((lab, d, p))
summ, perchr = [], []
for lab, d, p in runs:
    cnt = os.path.join(d, p + '.hapmers.count')
    rows = [l.rstrip('\n').split('\t') for l in open(cnt)][1:]
    tot = {}
    for asm, ctg, m, pa, size in rows:
        h = 'hap1' if 'hap1' in asm else 'hap2'
        m, pa = int(m), int(pa)
        t = tot.setdefault(h, [0, 0]); t[0] += m; t[1] += pa
        own, off = (pa, m) if h == 'hap1' else (m, pa)
        perchr.append([lab, h, ctg, m, pa, round(100 * own / (m + pa), 4) if m + pa else 'NA', round(100 * off / (m + pa), 4) if m + pa else 'NA'])
    comp = {}
    for l in open(os.path.join(d, p + '.completeness.stats')):
        a = l.split('\t')
        if 'hapmer' in a[1]:
            asm = 'hap1' if 'hap1' in a[0] else ('hap2' if 'hap2' in a[0] else 'both')
            par = 'mat' if ('mat' in a[1] or 'KOREF-S1M' in a[1]) else 'pat'
            comp[(asm, par)] = (int(a[2]), int(a[3]), float(a[4]))
    sw, pb = {}, {}
    for h in ('hap1', 'hap2'):
        f = glob.glob(os.path.join(d, f'{p}.*{h}*.100_20000.phased_block.stats'))[0]
        a = open(f).readline().rstrip('\n').split('\t')
        pb[h] = (int(a[1].replace(',', '')), a[2], a[4], a[5].replace(',', ''))   # num blocks, total, ..., block N50
        sw[h] = (int(a[-3]), int(a[-2]), a[-1])
    tm1, tp1 = tot['hap1']; tm2, tp2 = tot['hap2']
    pchr = [r for r in perchr if r[0] == lab and r[5] != 'NA' and re.fullmatch(r'chr[0-9XY]+', r[2])]
    minp = min(pchr, key=lambda r: r[5])
    ychr = [r for r in pchr if r[2] == 'chrY' and r[1] == 'hap1']
    summ.append([lab,
        comp[('hap1', 'pat')][1], comp[('hap1', 'mat')][1],
        f"{comp[('hap1','pat')][2]:.4f}", f"{comp[('hap2','mat')][2]:.4f}",
        f"{100*tm1/(tm1+tp1):.4f}", f"{100*tp2/(tm2+tp2):.4f}",
        sw['hap1'][2], sw['hap2'][2], sw['hap1'][0], sw['hap1'][1], sw['hap2'][0], sw['hap2'][1],
        pb['hap1'][0], pb['hap1'][3], pb['hap2'][0], pb['hap2'][3],
        f"{minp[1]}:{minp[2]}={minp[5]}",
        f"{ychr[0][4]}/{ychr[0][3]}={ychr[0][5]}" if ychr else 'NA'])
hdr = ['run', 'pat_hapmers', 'mat_hapmers', 'hap1_pat_completeness_pct', 'hap2_mat_completeness_pct',
       'hap1_offparent_(mat)_pct', 'hap2_offparent_(pat)_pct', 'hap1_switch_err', 'hap2_switch_err',
       'hap1_switches', 'hap1_markers', 'hap2_switches', 'hap2_markers', 'hap1_phase_blocks', 'hap1_block_N50', 'hap2_phase_blocks', 'hap2_block_N50',
       'min_per_chr_purity', 'chrY_hap1_pat/mat=purity']
with open(out + '.summary.tsv', 'w') as o:
    o.write('\t'.join(hdr) + '\n'); [o.write('\t'.join(map(str, r)) + '\n') for r in summ]
with open(out + '.per_chromosome.tsv', 'w') as o:
    o.write('run\thap\tcontig\tmaternal_hapmers\tpaternal_hapmers\town_parent_purity_pct\toff_parent_pct\n')
    [o.write('\t'.join(map(str, r)) + '\n') for r in perchr]
print(open(out + '.summary.tsv').read())
