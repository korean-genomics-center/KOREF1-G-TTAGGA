#!/bin/bash
# Build the >=2-tool concordant error set for one configuration.
# usage: run_errset.sh <FLAGGER_RUN: orig|run02> <NUCFLAG_SEXFIX: 0|1>
set -euo pipefail
O=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/22_Flagger_SecPhase_KnownIssues
export FLAGGER_RUN=$1 NUCFLAG_SEXFIX=$2
tag=$([ "$2" = 1 ] && echo sexfix || echo nosexfix)
export ERRSET_DIR=$O/work/errset_${1}_${tag}
mkdir -p "$ERRSET_DIR"
cd $O/scripts
python3 build_error_bins.py
python3 build_fig2_tracks.py
python3 partition_fig2_error_bases.py
python3 annotate_fig2_error_regions.py
