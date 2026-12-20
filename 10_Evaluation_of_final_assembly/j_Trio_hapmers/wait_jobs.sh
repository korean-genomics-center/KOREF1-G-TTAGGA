#!/bin/bash
# Wait (max $1 seconds) until any of the given SGE job IDs leaves the queue; print HM24 job status.
# Usage: wait_jobs.sh <max_seconds> <jobid> [jobid...]
max=$1; shift; t0=$(date +%s)
alive() { for j in "$@"; do qstat -u $USER | awk '{print $1}' | grep -qx "$j" || { echo "left_queue: $j"; return 1; }; done; return 0; }
while alive "$@"; do [ $(( $(date +%s) - t0 )) -ge $max ] && break; sleep 30; done
date; qstat -u $USER | grep -E "HM24" | awk '{print $1,$3,$5,$NF}' | sort | uniq -c | head -30
