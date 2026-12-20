#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Finish a 01_count_meryl.sh run whose post-count step died (SIGPIPE from `meryl statistics | head` under pipefail):
# requires <dir>/<name>.k<k>.full.meryl complete (merylIndex present) -> hist (if missing), stats, keep count>=2, remove full.
# Usage: qsub -pe smp 8 01d_finish_count.sh <dir> <name> <k>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-8}; cd $1; name=$2; k=$3
full=$name.k$k.full.meryl; final=$name.k$k.meryl
echo "start $(date) $1/$final"
if [ -s $final/merylIndex ] && [ ! -d $full ]; then echo "already done"; exit 0; fi
[ -s $full/merylIndex ] || { echo "full DB has no index"; exit 1; }
[ -s $name.k$k.full.hist ] || meryl histogram threads=$T $full > $name.k$k.full.hist
meryl statistics $full | awk 'NR<=12' > $name.k$k.full.stats
rm -rf $final; meryl greater-than 1 threads=$T output $final $full
meryl statistics $final | awk 'NR<=12' > $name.k$k.stats
rm -rf $full
echo "end $(date)"
