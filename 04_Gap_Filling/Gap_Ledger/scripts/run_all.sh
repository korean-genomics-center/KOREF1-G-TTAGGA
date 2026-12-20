#!/bin/bash
# Re-run the whole gap-closing ledger in order. Inputs are read only; everything is written under this folder
# (work/, results/, logs/). Set KOREF_ROOT, PY, MINIMAP2 and SAMTOOLS first if the defaults in 00_config.sh do not apply.
exec </dev/null
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; source "$D/00_config.sh"; mkdir -p "$L/logs"
run() { echo "[$(date +%H:%M:%S)] $1"; "${@:2}" > "$L/logs/${1%.*}.log" 2>&1; }
run 01_run_nscan.sh               bash "$D/01_run_nscan.sh"                 # N-runs in every FASTA of the lineage
run 02_track_gaps.py              "$PY" "$D/02_track_gaps.py"               # follow each scaffold gap through rounds R1-R9
run 04_map_flanks.sh              bash "$D/04_map_flanks.sh"                # flanks (03_extract_flanks.py) mapped to the final assembly
run 05_check_donor_filters.sh     bash "$D/05_check_donor_filters.sh"       # QV/Hamming filter of the R8 donor contigs
run 06_align_gapclosed_to_final.sh bash "$D/06_align_gapclosed_to_final.sh" # gap-closed vs final, for the lift-over
run 07_gapclosed_coords.py        "$PY" "$D/07_gapclosed_coords.py"         # gap intervals in the gap-closed FASTA
run 08_check_anchors.py           "$PY" "$D/08_check_anchors.py"            # anchors equal the original flank ends
run 09_lift_to_final.py           "$PY" "$D/09_lift_to_final.py"            # intervals in the final assembly
run 10_build_ledger.py            "$PY" "$D/10_build_ledger.py"             # results/gap_ledger.tsv and summaries
run 11_verify.py                  "$PY" "$D/11_verify.py"                   # consistency checks (all must PASS)
! grep -q FAIL "$L/logs/11_verify.log"
run 12_plot_figure.py             "$PY" "$D/12_plot_figure.py"              # Figure 4 of the article
echo "done; see $L/results"
