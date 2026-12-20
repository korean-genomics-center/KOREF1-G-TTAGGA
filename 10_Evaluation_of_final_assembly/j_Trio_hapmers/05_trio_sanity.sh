#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Trio relationship / labelling sanity checks on the NEW raw parental k21 DBs (count>=2):
#  (1) chrY: male-specific chrY k-mers of hap1 chrY (k-mers absent from hap2 assembly) present in each parent
#  (2) Mendelian: child HiFi 1n-window k-mers (25..60x) present in pat / mat / both / neither
#  (3) Platform: same 1n-window child HiFi k-mers present in child Illumina (>=2)
#  (4) OLD child-only 1n k-mers (from 02, k21): present in NEW pat / mat / child Illumina
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}
W=$D/work/sanity_k21; mkdir -p $W; cd $W
PAT=$D/work/meryl/parents/pat_KOREF-S1P.k21.meryl
MAT=$D/work/meryl/parents/mat_KOREF-S1M.k21.meryl
CIL=$D/work/meryl/child_illumina/child_KOREF1_IlluminaNovaSeq2021.k21.meryl
nk() { meryl statistics $1 | awk 'NR==3{print $2}'; }
o=$D/work/sanity_k21/sanity_counts.tsv; : > $o
# (1) chrY
[ -s chrY.hap1.fa ] || samtools faidx $ASM1 chrY > chrY.hap1.fa
[ -d chrY.meryl ] || meryl count k=21 threads=$T output chrY.meryl chrY.hap1.fa
[ -e hap2.k21.meryl ] || ln -s $OLD_EVAL/$(basename $ASM2 .fasta).meryl hap2.k21.meryl   # assembly k21 DB from original evaluation
[ -d chrY.spec.meryl ] || meryl difference threads=$T output chrY.spec.meryl [ equal-to 1 chrY.meryl ] hap2.k21.meryl
echo -e "chrY_specific_kmers\t$(nk chrY.spec.meryl)" >> $o
for p in PAT MAT CIL; do db=${!p}; meryl intersect threads=$T output y.$p.meryl $db chrY.spec.meryl; echo -e "chrY_specific_in_$p\t$(nk y.$p.meryl)" >> $o; meryl histogram y.$p.meryl > y.$p.hist; [ $p = MAT ] || rm -rf y.$p.meryl; done
# (2)(3) child 1n window
[ -d child1n.meryl ] || meryl less-than 61 [ greater-than 24 $CHILD_HIFI_K21 ] output child1n.meryl
echo -e "child1n_kmers\t$(nk child1n.meryl)" >> $o
meryl intersect threads=$T output c.pat.meryl child1n.meryl $PAT;  echo -e "child1n_in_pat\t$(nk c.pat.meryl)" >> $o
meryl intersect threads=$T output c.mat.meryl child1n.meryl $MAT;  echo -e "child1n_in_mat\t$(nk c.mat.meryl)" >> $o
meryl intersect threads=$T output c.both.meryl c.pat.meryl $MAT;   echo -e "child1n_in_both\t$(nk c.both.meryl)" >> $o
meryl difference threads=$T output c.neither.meryl child1n.meryl $PAT $MAT; echo -e "child1n_in_neither\t$(nk c.neither.meryl)" >> $o
meryl intersect threads=$T output c.neither.cil.meryl c.neither.meryl $CIL; echo -e "child1n_in_neither_in_childIllumina\t$(nk c.neither.cil.meryl)" >> $o
meryl intersect threads=$T output c.cil.meryl child1n.meryl $CIL; echo -e "child1n_in_childIllumina\t$(nk c.cil.meryl)" >> $o
rm -rf c.pat.meryl c.mat.meryl c.both.meryl c.cil.meryl
# (4) OLD child-only 1n
CO=$D/work/diag_old_k21/co1n.meryl
echo -e "old_childonly1n\t$(nk $CO)" >> $o
for p in PAT MAT CIL; do db=${!p}; meryl intersect threads=$T output co.$p.meryl $db $CO; echo -e "old_childonly1n_in_new_$p\t$(nk co.$p.meryl)" >> $o; meryl histogram co.$p.meryl > co.new$p.count.hist; rm -rf co.$p.meryl; done
meryl difference threads=$T output co.newneither.meryl $CO $PAT $MAT; echo -e "old_childonly1n_in_new_neither\t$(nk co.newneither.meryl)" >> $o
meryl intersect threads=$T output co.newneither.cil.meryl co.newneither.meryl $CIL; echo -e "old_childonly1n_in_new_neither_in_childIllumina\t$(nk co.newneither.cil.meryl)" >> $o
# (5) GC content (platform-bias signature): child 1n k-mers absent from both NEW parental DBs vs all child 1n k-mers (1/50 sample)
gc() { awk '{s=$1; n=gsub(/[GCgc]/,"",s); h[int(100*n/21/5)*5]++} END{for(x in h) print x"\t"h[x]}' | sort -k1,1n; }
meryl print c.neither.meryl | gc > gc.child1n_neither.tsv
meryl print child1n.meryl | awk 'NR%50==0' | gc > gc.child1n_all_sub50.tsv
meryl print co.newneither.meryl | gc > gc.old_childonly1n_newneither.tsv
cat $o; echo end $(date)
