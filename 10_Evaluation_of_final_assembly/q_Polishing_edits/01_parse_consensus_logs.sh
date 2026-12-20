#!/bin/bash
# Parse every bcftools-consensus SGE script/log written by the polishing pipeline (read-only)
# and tabulate: script id, finish time, "Applied N variants" (bcftools stderr), input VCF, input FASTA, output FASTA.
# Output: results/consensus_runs_all.tsv
set -euo pipefail
B=/path/to/KOREF/Workspace/KOREF_Assembly/Analysis/Polishing/Bcftools_Consensus
O=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/31_Polishing_EditCounts
OUT=$O/results/consensus_runs_all.tsv
echo -e "script_id\tfinished\tapplied_variants\tstderr_error_lines\tvcf\tref_fasta\tout_fasta" > $OUT
for f in $B/sh/*.sh; do
  b=$(basename $f .sh)
  cmd=$(grep -o 'bcftools consensus.*' $f | head -1 || true)
  vcf=$(echo "$cmd" | awk '{print $3}')
  ref=$(echo "$cmd" | grep -o ' -f [^ ]*' | awk '{print $2}' || true)
  out=$(echo "$cmd" | grep -o '> [^ ]*' | tail -1 | awk '{print $2}' || true)
  fin=$(grep -h 'Finished' $B/log/$b.stdout 2>/dev/null | sed 's/.*: //' || true)
  app=$(grep -h 'Applied' $B/log/$b.stderr 2>/dev/null | awk '{print $2}' | tr '\n' ',' | sed 's/,$//' || true)
  nerr=$(grep -c -i 'error' $B/log/$b.stderr 2>/dev/null || true)
  echo -e "$b\t${fin:-NA}\t${app:-NA}\t${nerr:-NA}\t${vcf:-NA}\t${ref:-NA}\t${out:-NA}" >> $OUT
done
echo "wrote $OUT ($(($(wc -l < $OUT)-1)) runs)"
