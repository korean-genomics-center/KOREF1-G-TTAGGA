#!/usr/bin/env bash
#$ -S /bin/bash
#$ -q all.q
#$ -pe smp 1
#$ -cwd
# Copy of 27_OpGen_rDNA_Validation/scripts/03_maligner_dp_task.sh (identical maligner_dp parameters; only the paths file differs).
# One maligner_dp job per line of $TASKS (query_maps <tab> ref_maps <tab> out_aln).
# maligner_dp defaults (designed for OpGen/Argus molecule maps): query miss penalty 18, reference miss penalty 3,
# sizing sd = max(500 bp, 5%), <=2 consecutive unmatched query sites, <=5 consecutive unmatched reference sites,
# query rescaling 0.85-1.15; both maps smoothed at 1 kb.
set -Eeuo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/32_OpticalMap_LC3_chr15/config/paths.env
TASK_ID="${SGE_TASK_ID:?}"
line="$(sed -n "${TASK_ID}p" "$TASKS")"
read -r q ref out <<< "$line"
[[ -s "$out.done" ]] && { echo "[skip] $out"; exit 0; }
mkdir -p "$(dirname "$out")"
"$MALIGNER_BIN_DIR/maligner_dp" -q 18 -r 3 --sd-rate 0.05 --min-sd 500 \
  --query-max-misses 2 --ref-max-misses 5 --max-alignments "${MAX_ALN:-10}" \
  "$q" "$ref" > "$out.tmp" 2> "$out.log.tmp"
mv "$out.tmp" "$out"; tail -3 "$out.log.tmp" > "$out.log"; rm -f "$out.log.tmp"
echo "done $(date --iso-8601=seconds) records=$(( $(wc -l < "$out") - 1 ))" > "$out.done"
