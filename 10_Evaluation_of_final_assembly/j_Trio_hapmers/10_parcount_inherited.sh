#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# NEW-data analogue of 02: parental count distribution of parent-specific k-mers (NEW raw-read DBs, count>=2,
# absent from the other parent) that are present in the child HiFi 1n window (25..60x).
# The fraction with parental count <= c is what a parent-only cutoff ">c" would push into "child-only".
# Usage: qsub -pe smp 8 10_parcount_inherited.sh <k>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}; K=$1
eval CHILD=\$CHILD_HIFI_K$K
PC=$D/work/hapmers/parents_new_k$K
W=$D/work/diag_new_k$K; mkdir -p $W; cd $W
[ -s child1n.meryl/merylIndex ] || meryl less-than 61 [ greater-than 24 $CHILD ] output child1n.meryl
for s in pat mat; do
  meryl intersect threads=$T output $s.inh1n.parcnt.meryl $PC/${s}_not_other.meryl child1n.meryl   # counts from parent DB
  meryl histogram $s.inh1n.parcnt.meryl > $s.inh1n.parcnt.hist
  rm -rf $s.inh1n.parcnt.meryl
done
echo end $(date)
