#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
JOBS_DIR="$SCRIPT_DIR/jobs"
SUBMIT_LOG="$SCRIPT_DIR/submission.$(date +%Y%m%dT%H%M%S).tsv"
printf "sample	step	job_id	script
" > "$SUBMIT_LOG"
submit_job() {
  local sample="$1" step="$2" script="$3" hold="${4:-}"
  local args=(-terse)
  if [[ -n "$hold" ]]; then
    args=(-terse -hold_jid "$hold")
  fi
  local jid
  jid=$(qsub "${args[@]}" "$script")
  printf "%s	%s	%s	%s
" "$sample" "$step" "$jid" "$script" | tee -a "$SUBMIT_LOG" >&2
  printf "%s" "$jid"
}

hifi_align=$(submit_job HiFi_1kb_QV20 align "$JOBS_DIR/01_align_HiFi_1kb_QV20.sh")
hifi_sec=$(submit_job HiFi_1kb_QV20 secphase_correct "$JOBS_DIR/02_secphase_correct_HiFi_1kb_QV20.sh" "$hifi_align")
hifi_cov=$(submit_job HiFi_1kb_QV20 bam2cov "$JOBS_DIR/03_bam2cov_HiFi_1kb_QV20.sh" "$hifi_sec")
hifi_flagger=$(submit_job HiFi_1kb_QV20 flagger "$JOBS_DIR/04_flagger_HiFi_1kb_QV20.sh" "$hifi_cov")

ont_align=$(submit_job ONT_10kb_QV15 align "$JOBS_DIR/01_align_ONT_10kb_QV15.sh")
ont_sec=$(submit_job ONT_10kb_QV15 secphase_correct "$JOBS_DIR/02_secphase_correct_ONT_10kb_QV15.sh" "$ont_align")
ont_cov=$(submit_job ONT_10kb_QV15 bam2cov "$JOBS_DIR/03_bam2cov_ONT_10kb_QV15.sh" "$ont_sec")
ont_flagger=$(submit_job ONT_10kb_QV15 flagger "$JOBS_DIR/04_flagger_ONT_10kb_QV15.sh" "$ont_cov")

summary_hold="$hifi_flagger,$ont_flagger"
summary_jid=$(submit_job ALL summarize "$JOBS_DIR/05_summarize_flagger_outputs.sh" "$summary_hold")

echo "Submission log: $SUBMIT_LOG"
echo "Monitor: qstat -j $hifi_align,$hifi_sec,$hifi_cov,$hifi_flagger,$ont_align,$ont_sec,$ont_cov,$ont_flagger,$summary_jid"
