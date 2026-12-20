#!/bin/bash
# Assemble final tables/figures into results/ (run on head node; light).
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
H=$D/work/hapmers; E=$D/work/eval; T=$D/results/tables; F=$D/results/figures; mkdir -p $T $F
P=$PYPLOT
# 1) S1-equivalent spectra, before/after (k31 = original Fig 2; k21 = k used for the trio evaluation)
$P $D/scripts/06_plot_hapmer_spectra.py $F/FigS1_hapmer_spectra_k31_old_vs_new \
  "OLD k31 (S1; trimmed parents, >4)=$OLD_HD/Hapmer_diff_k31/inherited_hapmers.hist" \
  "NEW k31 auto (raw parents, Merqury >7)=$H/NEW_k31_HiFi_auto/inherited_hapmers.hist" \
  "NEW k31 primary (raw parents, >3)=$H/NEW_k31_HiFi_par3/inherited_hapmers.hist" > /dev/null
$P $D/scripts/06_plot_hapmer_spectra.py $F/FigS1_hapmer_spectra_k21_old_vs_new \
  "OLD k21 (trimmed parents, >4)=$OLD_HD/Hapmer_diff_k21/inherited_hapmers.hist" \
  "NEW k21 auto (raw parents, Merqury >8)=$H/NEW_k21_HiFi_auto/inherited_hapmers.hist" \
  "NEW k21 primary (raw parents, >3)=$H/NEW_k21_HiFi_par3/inherited_hapmers.hist" \
  "NEW k21 child-Illumina (raw parents, >1)=$H/NEW_k21_CIL_par1/inherited_hapmers.hist" > /dev/null
# all sets in one metrics table
$P $D/scripts/06_plot_hapmer_spectra.py $D/work/plots/all_spectra \
  "OLD_k31=$OLD_HD/Hapmer_diff_k31/inherited_hapmers.hist" "OLD_k31_repro=$H/OLD_k31_HiFi_auto/inherited_hapmers.hist" \
  "NEW_k31_auto=$H/NEW_k31_HiFi_auto/inherited_hapmers.hist" "NEW_k31_par3=$H/NEW_k31_HiFi_par3/inherited_hapmers.hist" "NEW_k31_par1=$H/NEW_k31_HiFi_par1/inherited_hapmers.hist" \
  "OLD_k21=$OLD_HD/Hapmer_diff_k21/inherited_hapmers.hist" "NEW_k21_auto=$H/NEW_k21_HiFi_auto/inherited_hapmers.hist" \
  "NEW_k21_par3=$H/NEW_k21_HiFi_par3/inherited_hapmers.hist" "NEW_k21_par1=$H/NEW_k21_HiFi_par1/inherited_hapmers.hist" \
  "NEW_k21_CIL_par1=$H/NEW_k21_CIL_par1/inherited_hapmers.hist" > /dev/null
cp $D/work/plots/all_spectra.metrics.tsv $T/hapmer_spectra_metrics.tsv
# 2) diagnostics
for k in 21 31; do $P $D/scripts/08_plot_diagnostics.py $F/Fig_diag_parental_counts_k$k $D $k 3 > /dev/null; mv $F/Fig_diag_parental_counts_k$k.tsv $T/diag_parental_counts_k$k.tsv; done
# 3) trio evaluation summary (final assembly)
args=("OLD_k21_published=$E/OLD_k21_control:KOREF1_FinalASM.hapmerOLD.k21"
      "NEW_k21_primary_par3=$E/NEW_k21_par3:KOREF1_FinalASM.hapmerNEWpar3.k21"
      "NEW_k21_auto=$E/NEW_k21:KOREF1_FinalASM.hapmerNEW.k21"
      "NEW_k21_par1=$E/NEW_k21_par1:KOREF1_FinalASM.hapmerNEWpar1.k21"
      "NEW_k21_par3_child1n=$E/NEW_k21_par3_1n:KOREF1_FinalASM.hapmerNEWpar3_1n.k21")
ls $E/NEW_k31_par3/*hap2*.phased_block.stats >/dev/null 2>&1 && args+=("NEW_k31_primary_par3=$E/NEW_k31_par3:KOREF1_FinalASM.hapmerNEWpar3.k31")
ls $E/NEW_k31/*hap2*.phased_block.stats >/dev/null 2>&1 && args+=("NEW_k31_auto=$E/NEW_k31:KOREF1_FinalASM.hapmerNEW.k31")
$P $D/scripts/07_summarize_eval.py $T/trio_eval "${args[@]}" > /dev/null
# 4) hap-mer set table + per-chromosome figure
$P $D/scripts/13_hapmer_sets_table.py $D $T/hapmer_sets.tsv $T/trio_eval.per_chromosome.tsv $F/Fig_per_chromosome_offparent \
  "OLD_k21=$OLD_HD/Hapmer_diff_k21" "OLD_k31=$OLD_HD/Hapmer_diff_k31" \
  "NEW_k21_auto=$H/NEW_k21_HiFi_auto" "NEW_k21_par3=$H/NEW_k21_HiFi_par3" "NEW_k21_par1=$H/NEW_k21_HiFi_par1" "NEW_k21_CIL_par1=$H/NEW_k21_CIL_par1" \
  "NEW_k31_auto=$H/NEW_k31_HiFi_auto" "NEW_k31_par3=$H/NEW_k31_HiFi_par3" "NEW_k31_par1=$H/NEW_k31_HiFi_par1" > /dev/null
# 5) sanity / platform / par1-extra diagnostics
cp $D/work/sanity_k21/sanity_counts.tsv $T/sanity_trio_k21.tsv
$P - <<EOF > $T/gc_child1n_absent_from_parents_k21.tsv
def rd(f): return {int(l.split()[0]): int(l.split()[1]) for l in open(f)}
a=rd('$D/work/sanity_k21/gc.child1n_all_sub50.tsv'); b=rd('$D/work/sanity_k21/gc.child1n_neither.tsv'); ta=sum(a.values()); tb=sum(b.values())
print('gc_bin_pct(21-mer GC, 5% bins)\tall_child1n_kmers_pct(1/50 sample)\tchild1n_absent_from_both_parents_pct')
for x in sorted(set(a)|set(b)): print(f'{x}\t{100*a.get(x,0)/ta:.3f}\t{100*b.get(x,0)/tb:.3f}')
EOF
cp $D/work/diag_par1_extra_k21/extra_counts.tsv $T/par1_extra_hapmers_k21.tsv
for f in $D/work/diag_par1_extra_k21/*.hist; do b=$(basename $f .hist); awk -v b=$b '{print b"\t"$1"\t"$2}' $f; done > $T/par1_extra_hapmers_k21_histograms.tsv
$P - <<EOF > $T/offparent_vs_chromosome_gc.tsv
import collections
from scipy.stats import spearmanr
gc={}
for i,l in enumerate(open('$D/work/chrom_gc.tsv')):
    if i: h,c,L,g=l.rstrip().split('\t'); gc[(h,c)]=float(g)
pc=collections.defaultdict(dict)
for i,l in enumerate(open('$T/trio_eval.per_chromosome.tsv')):
    a=l.rstrip('\n').split('\t')
    if i and a[6]!='NA': pc[a[0]][(a[1],a[2])]=float(a[6])
print('run\tn_autosomes\tspearman_rho_GC_vs_offparent\tp')
for run,d in pc.items():
    ks=[k for k in d if k in gc and k[1] not in ('chrX','chrY') and k[1].startswith('chr')]
    r,p=spearmanr([gc[k] for k in ks],[d[k] for k in ks]); print(f'{run}\t{len(ks)}\t{r:.3f}\t{p:.2e}')
EOF
cp $D/work/chrom_gc.tsv $T/chromosome_gc.tsv
ls -la $T $F
