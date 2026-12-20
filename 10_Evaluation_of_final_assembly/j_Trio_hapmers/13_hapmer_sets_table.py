#!/usr/bin/env python3
"""Table of hap-mer sets (inputs, cutoffs, sizes) and per-chromosome purity figure (old vs new).
Usage: 13_hapmer_sets_table.py <D> <out_table> <per_chromosome.tsv> <out_fig_prefix> <set_label=dir> ...
For OLD sets the original Merqury directory files are parsed (cutoffs.txt, *.filt, *.ploidy)."""
import sys, os, glob, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

D, out_tab, perchr, fig = sys.argv[1:5]
sets = [a.split('=', 1) for a in sys.argv[5:]]

def ploidy1(f):  # 1n depth from kmerHistToPloidyDepth output
    if not f or not os.path.exists(f): return 'NA'
    for l in open(f):
        a = l.split()
        if a and a[0] == '1': return a[1]
    return 'NA'

def first(pattern):
    g = sorted(glob.glob(pattern)); return g[0] if g else None

rows = []
for lab, d in sets:
    r = {'set': lab, 'dir': os.path.relpath(d, D) if d.startswith(D) else d}
    if os.path.exists(f'{d}/cutoffs.full.txt'):     # produced by 03_hapmers.sh
        cf = dict(l.rstrip('\n').split('\t') for l in open(f'{d}/cutoffs.full.txt'))
        ct = dict(l.rstrip('\n').split('\t') for l in open(f'{d}/counts.txt'))
        pc = open(f'{d}/run.params').read().split('PARCACHE')[0]
        for s in ('pat', 'mat'):
            r[f'{s}_parent_only_cutoff'] = cf.get(f'{s}_parental_only_cutoff')
            r[f'{s}_child_cutoff'] = cf.get(f'{s}_inherited_child_cutoff')
            only = [v for k, v in ct.items() if k.startswith(f'{s}.only')]
            r[f'{s}_parent_specific_kmers'] = only[0] if only else 'NA'
            r[f'{s}_inherited'] = ct.get(f'{s}.inherited'); r[f'{s}_hapmers'] = ct.get(f'{s}.hapmer')
            r[f'{s}_inherited_1n_child_depth'] = ploidy1(f'{d}/{s}.inherited.hist.ploidy')
        k = 'k31' if 'k31' in lab else 'k21'
        pcd = f'{D}/work/hapmers/parents_new_{k}' if 'NEW' in lab else f'{d}/parents'
        for s in ('pat', 'mat'): r[f'{s}_parent_specific_1n_depth'] = ploidy1(f'{pcd}/{s}_not_other.hist.ploidy')
    else:                                          # original Merqury output dir (OLD)
        for s, idn in (('pat', 'KOREF-S1P'), ('mat', 'KOREF-S1M')):
            r[f'{s}_parent_only_cutoff'] = '>' + open(first(f'{d}/{idn}*_not_*.filt')).read().strip()
            r[f'{s}_child_cutoff'] = '>' + open(first(f'{d}/{idn}*.inherited.filt')).read().strip()
            r[f'{s}_parent_specific_1n_depth'] = ploidy1(first(f'{d}/{idn}*_not_*.hist.ploidy'))
            r[f'{s}_inherited_1n_child_depth'] = ploidy1(first(f'{d}/{idn}*.inherited.hist.ploidy'))
            for key in ('parent_specific_kmers', 'inherited', 'hapmers'): r[f'{s}_{key}'] = 'see_eval' if key == 'hapmers' else 'NA'
    rows.append(r)
cols = ['set', 'dir'] + [f'{s}_{c}' for s in ('pat', 'mat') for c in ('parent_specific_1n_depth', 'parent_only_cutoff', 'parent_specific_kmers',
                                                                     'inherited', 'inherited_1n_child_depth', 'child_cutoff', 'hapmers')]
with open(out_tab, 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows: o.write('\t'.join(str(r.get(c, 'NA')) for c in cols) + '\n')
print(open(out_tab).read())

# per-chromosome purity (own-parent hap-mer fraction), one panel per haplotype, all runs
pc = collections.defaultdict(dict)
for i, l in enumerate(open(perchr)):
    a = l.rstrip('\n').split('\t')
    if i == 0 or a[5] == 'NA': continue
    if not (a[2].startswith('chr') and a[2][3:] in [str(x) for x in range(1, 23)] + ['X', 'Y']): continue
    pc[(a[0], a[1])][a[2]] = float(a[6])
runs = list(dict.fromkeys(k[0] for k in pc))
chroms = [f'chr{x}' for x in list(range(1, 23)) + ['X', 'Y']]
fig_, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True)
pal = ['#999999', '#3B6FB6', '#E9A23B', '#2A9D8F', '#D1495B', '#6A4C93']
for ax, h in zip(axes, ('hap1', 'hap2')):
    w = 0.8 / len(runs)
    for j, run in enumerate(runs):
        d = pc.get((run, h), {})
        xs = [i + (j - (len(runs) - 1) / 2) * w for i, c in enumerate(chroms) if c in d]
        ax.bar(xs, [d[c] for c in chroms if c in d], width=w, color=pal[j % len(pal)], label=run)
    ax.set_ylabel(f'{h} off-parent hap-mers (%)'); ax.set_title(f'{h} ({"paternal" if h == "hap1" else "maternal"})', fontsize=9, loc='left')
    ax.spines[['top', 'right']].set_visible(False)
axes[1].set_xticks(range(len(chroms))); axes[1].set_xticklabels(chroms, rotation=90, fontsize=8)
axes[0].legend(frameon=False, fontsize=8, ncol=len(runs))
fig_.tight_layout(); fig_.savefig(fig + '.png', dpi=200); fig_.savefig(fig + '.pdf')
