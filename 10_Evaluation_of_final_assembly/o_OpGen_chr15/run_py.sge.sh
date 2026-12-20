#!/usr/bin/env bash
#$ -S /bin/bash
#$ -q all.q
#$ -pe smp 2
#$ -cwd
# Generic SGE wrapper: run one python script of this analysis; stdout/stderr to logs/<name>.{stdout,stderr}.log
# usage: qsub -N om32_x -v SCRIPT=<path>,NAME=<logname>[,ARGS="..."] run_py.sge.sh
set -Eeuo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/32_OpticalMap_LC3_chr15/config/paths.env
export PYTHONDONTWRITEBYTECODE=1
"$PY" "$SCRIPT" ${ARGS:-} > "$ANALYSIS_DIR/logs/$NAME.stdout.log" 2> "$ANALYSIS_DIR/logs/$NAME.stderr.log"
echo "done $(date --iso-8601=seconds)"
