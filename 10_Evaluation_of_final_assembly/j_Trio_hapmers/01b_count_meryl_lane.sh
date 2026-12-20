#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
#$ -cwd
# Per-lane meryl count of RAW (untrimmed, no N filter) parental reads; array task 1..16:
#   tasks 1-8  = paternal KOREF-S1P lanes L1..L8 (R1+R2), tasks 9-16 = maternal KOREF-S1M lanes L1..L8.
# Faster than one 16-file job (gzip decompression is the bottleneck); lanes are merged by 01c_merge_lanes.sh.
# Usage: qsub -t 1-16 -tc N -pe smp 4 -v K=31 01b_count_meryl_lane.sh
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
T=${NSLOTS:-4}; i=$SGE_TASK_ID
if [ $i -le 8 ]; then name=pat_KOREF-S1P; dir=$RAW_PAT_DIR; id=KOREF-S1P; L=$i
else name=mat_KOREF-S1M; dir=$RAW_MAT_DIR; id=KOREF-S1M; L=$((i-8)); fi
out=$D/work/meryl/parents/lanes; mkdir -p $out; cd $out
db=$name.L$L.k$K.meryl
echo "start $(date) host=$(hostname) task=$i $db"
if [ -s $db/merylIndex ]; then echo "skip $db"; exit 0; fi
rm -rf $db.tmp
meryl count k=$K threads=$T memory=60 output $db.tmp $dir/${id}_L${L}_R1.fq.gz $dir/${id}_L${L}_R2.fq.gz
mv $db.tmp $db
echo "end $(date)"
