#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
#$ -N KOREF28_COUNT_READS
#$ -t 1-24
#$ -tc 3
#$ -pe smp 16
#$ -l h_vmem=6G
#$ -j y
#$ -o /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/sge
# meryl count of one raw read file at one k. Task t: file = row ((t-1) % 12) + 1 of config/read_files.tsv, k = 21 for
# t <= 12, 31 otherwise. Output: work/read_parts/<platform>.<name>.k<k>.meryl (+ .DONE).
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/config/env.sh
t=${SGE_TASK_ID:?}; n=$(( (t - 1) % 12 + 1 )); K=$( (( t <= 12 )) && echo 21 || echo 31 )
read -r PL NAME FQ < <(/usr/bin/awk -F'\t' -v n=$n 'NR == n {print $1, $2, $3}' $A/config/read_files.tsv)
test -s "$FQ"
OUT=$W/read_parts/$PL.$NAME.k$K.meryl
[[ -e $OUT.DONE ]] && { echo "done already $OUT"; exit 0; }
echo "start $(date -Is) host=$(hostname) job=${JOB_ID:-local}.$t $PL $NAME k$K $FQ"
# The final DB name appears only after a successful count (mv .partial). Jobs 56307 tasks 1-11 counted, then exited 141
# (SIGPIPE from "meryl statistics | head" under pipefail) before writing .DONE; such DBs are not recounted.
if [[ -s $OUT/merylIndex && ! -e $OUT.partial ]]; then echo "count already complete: $OUT"; else
  rm -rf $OUT.partial
  meryl count k=$K threads=${NSLOTS:-16} memory=80 output $OUT.partial "$FQ" > $OUT.count.log 2>&1
  rm -rf $OUT; mv $OUT.partial $OUT
fi
meryl statistics $OUT 2> /dev/null | /usr/bin/awk 'NR <= 4'
date -Is > $OUT.DONE
echo "end $(date -Is) exit 0"
