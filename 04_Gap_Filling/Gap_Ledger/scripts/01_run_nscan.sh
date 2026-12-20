#!/bin/bash
# Scan N-runs in every FASTA of the gap-closing lineage (parallel; skips finished ones)
exec </dev/null
source "$(dirname "$0")/00_config.sh"
mkdir -p $L/work/nscan
while IFS=$'\t' read h lab f; do
  o=$L/work/nscan/$h.$lab
  [ -s $o.done ] && continue
  [ -s "$f" ] || { echo "MISSING $h $lab $f"; continue; }
  $PY $L/scripts/01_nscan.py "$f" $o > $o.log 2>&1 &
done < <(fasta_list)
wait
echo all_done
