#!/usr/bin/env python3
"""Fig 2 equivalent before/after: child k-mer spectrum split into paternal / maternal / shared / child-only.
Usage: 06_plot_hapmer_spectra.py <out_prefix> <label1>=<hist1> [<label2>=<hist2> ...]
hist = Merqury inherited_hapmers.hist (k-mer, multiplicity, count). Writes <out_prefix>.png/.pdf and <out_prefix>.metrics.tsv"""
import sys, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

def canon(lab):
    l = lab.lower()
    if 'child' in l or 'read' in l: return 'child-only'
    if 'shared' in l or 'shrd' in l: return 'shared'
    if 'koref-s1p' in l or 'pat' in l: return 'paternal'
    if 'koref-s1m' in l or 'mat' in l: return 'maternal'
    raise ValueError(lab)

def read(f):
    d = collections.defaultdict(dict)
    for i, line in enumerate(open(f)):
        a = line.rstrip('\n').split('\t')
        if i == 0 and a[1] == 'kmer_multiplicity': continue
        d[canon(a[0])][int(a[1])] = int(a[2])
    return d

out = sys.argv[1]; runs = [x.split('=', 1) for x in sys.argv[2:]]
col = {'paternal': '#3B6FB6', 'maternal': '#D1495B', 'shared': '#7A7A7A', 'child-only': '#E9A23B'}
fig, axes = plt.subplots(1, len(runs), figsize=(4.6 * len(runs), 3.8), squeeze=False)
rows = []
for ax, (lab, f) in zip(axes[0], runs):
    d = read(f)
    pat = d['paternal']
    v = min(x for x in pat if pat[x] > 0)
    while pat.get(v + 1, 0) < pat.get(v, 0): v += 1   # first valley after the error tail (from first populated bin)
    peak = max((x for x in pat if v <= x <= 120), key=lambda x: pat[x])  # 1n peak of paternal (inherited) k-mers
    w = range(int(round(peak * 0.6)), int(round(peak * 1.4)) + 1)  # 1n window
    tot = {k: sum(d[k].get(x, 0) for x in w) for k in col}
    allw = sum(tot.values())
    co = d['child-only']; co_peak = co.get(peak, 0)
    co_max = max((x for x in d['child-only'] if 10 <= x <= 200), key=lambda x: d['child-only'][x])
    rows.append([lab, peak, pat[peak], d['maternal'].get(peak, 0), co_peak, round(100 * co_peak / pat[peak], 2),
                 f'{w.start}-{w.stop-1}', tot['paternal'], tot['maternal'], tot['shared'], tot['child-only'],
                 round(100 * tot['child-only'] / allw, 3), co_max,
                 max(d['child-only'].get(x, 0) for x in w), round(100 * max(d['child-only'].get(x, 0) for x in w) / pat[peak], 2),
                 round(100 * tot['child-only'] / (tot['paternal'] + tot['maternal'] + tot['child-only']), 2),
                 any(co.get(x, 0) > co.get(x - 3, 0) and co.get(x, 0) > co.get(x + 3, 0) for x in w)])
    for k in ['shared', 'paternal', 'maternal', 'child-only']:
        xs = sorted(x for x in d[k] if x <= 150); ax.plot(xs, [d[k][x] / 1e6 for x in xs], color=col[k], lw=1.4, label=k)
    ax.set_xlim(0, 150); ax.set_ylim(0, max(pat[peak], max(d['maternal'].get(x, 0) for x in w)) / 1e6 * 1.35)
    ax.set_title(lab, fontsize=9); ax.set_xlabel('child k-mer multiplicity'); ax.set_ylabel('distinct k-mers (M)')
    ax.text(0.98, 0.95, f'child-only/paternal at {peak}x: {rows[-1][5]}%\nchild-only in 1n window: {rows[-1][11]}%',
            transform=ax.transAxes, ha='right', va='top', fontsize=7)
    ax.spines[['top', 'right']].set_visible(False)
axes[0][0].legend(frameon=False, fontsize=8, loc='center right')
fig.tight_layout(); fig.savefig(out + '.png', dpi=200); fig.savefig(out + '.pdf')
hdr = ['run', 'paternal_1n_peak_x', 'paternal_at_peak', 'maternal_at_peak', 'childonly_at_peak', 'childonly_over_paternal_at_peak_pct',
       'window_1n', 'paternal_1n', 'maternal_1n', 'shared_1n', 'childonly_1n', 'childonly_frac_of_child_1n_pct', 'childonly_mode_x_10to200',
       'childonly_max_in_1n', 'childonly_max_in_1n_over_paternal_peak_pct', 'childonly_over_(pat+mat+childonly)_1n_pct', 'childonly_has_local_peak_in_1n_window']
with open(out + '.metrics.tsv', 'w') as o:
    o.write('\t'.join(hdr) + '\n'); [o.write('\t'.join(map(str, r)) + '\n') for r in rows]
print(open(out + '.metrics.tsv').read())
