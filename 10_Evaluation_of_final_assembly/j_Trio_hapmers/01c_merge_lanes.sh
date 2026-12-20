#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Merge per-lane DBs from 01b (union-sum), write full histogram/statistics, keep count >= 2 (as 01_count_meryl.sh).
# Usage: qsub -pe smp 8 01c_merge_lanes.sh <name: pat_KOREF-S1P|mat_KOREF-S1M> <k>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}; name=$1; K=$2
cd $D/work/meryl/parents
full=$name.k$K.full.meryl; final=$name.k$K.meryl
echo "start $(date) host=$(hostname) $final"
if [ -s $final/merylIndex ]; then echo "skip $final"; exit 0; fi
n=$(ls -d lanes/$name.L?.k$K.meryl | wc -l); [ $n -eq 8 ] || { echo "only $n lane DBs"; exit 1; }
for l in lanes/$name.L?.k$K.meryl; do [ -s $l/merylIndex ] || { echo "missing $l"; exit 1; }; done
[ -s $full/merylIndex ] || meryl union-sum threads=$T output $full lanes/$name.L?.k$K.meryl
meryl histogram threads=$T $full > $name.k$K.full.hist
meryl statistics $full | awk "NR<=12" > $name.k$K.full.stats
meryl greater-than 1 threads=$T output $final $full
meryl statistics $final | awk "NR<=12" > $name.k$K.stats
rm -rf $full lanes/$name.L?.k$K.meryl
echo "end $(date)"
