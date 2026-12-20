#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
#$ -N KOREF28_MERGE_READS
#$ -t 1-4
#$ -tc 2
#$ -pe smp 16
#$ -l h_vmem=4G
#$ -j y
#$ -o /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/sge
# union-sum of the per-file DBs of one platform at one k (exact counts). Tasks: 1 hifi k21, 2 illumina k21, 3 hifi k31,
# 4 illumina k31. Output: work/read_dbs/<platform>_raw.k<k>.meryl (+ .hist, .stats, .DONE). Per-file parts are removed
# after a successful merge.
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/config/env.sh
t=${SGE_TASK_ID:?}; PL=$( (( t % 2 == 1 )) && echo hifi || echo illumina ); K=$( (( t <= 2 )) && echo 21 || echo 31 )
NEXP=$(/usr/bin/awk -F'\t' -v p=$PL '$1 == p' $A/config/read_files.tsv | wc -l)
PARTS=(); while read -r NAME; do d=$W/read_parts/$PL.$NAME.k$K.meryl; test -e $d.DONE; PARTS+=($d); done < <(/usr/bin/awk -F'\t' -v p=$PL '$1 == p {print $2}' $A/config/read_files.tsv)
test ${#PARTS[@]} -eq $NEXP
OUT=$W/read_dbs/${PL}_raw.k$K.meryl
[[ -e $OUT.DONE ]] && { echo "done already $OUT"; exit 0; }
echo "start $(date -Is) job=${JOB_ID:-local}.$t $PL k$K parts=${#PARTS[@]}"
rm -rf $OUT.partial
meryl union-sum threads=${NSLOTS:-16} output $OUT.partial "${PARTS[@]}" > /dev/null 2>&1
rm -rf $OUT; mv $OUT.partial $OUT
meryl statistics $OUT 2> /dev/null | /usr/bin/awk 'NR <= 20' > ${OUT%.meryl}.stats
meryl histogram $OUT > ${OUT%.meryl}.hist 2> /dev/null
/usr/bin/awk 'NR <= 4' ${OUT%.meryl}.stats
date -Is > $OUT.DONE
for d in "${PARTS[@]}"; do rm -rf "${d:?}"; done
echo "end $(date -Is) exit 0"
