#!/usr/bin/env bash
# Build in-silico Nt.BspQI CMAP of the concatenated diploid assembly (chrN_Hap1 / chrN_Hap2 / chrX / chrY)
# and align the legacy Bionano consensus maps ONCE against it with Solve 3.8.3.1 runCharacterize.
#   run A (primary): optArguments_nonhaplotype_irys.xml characterizeDefault (unmodified copy in config/)
#   run B (secondary placements): same + -MultiMatches 5 -MultiMatchesDelta 50 -MultiMatchesFilter 2
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 16
#$ -N om26_align
set -Eeuo pipefail
D=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation
source "$D/config/paths.env"
THREADS=${NSLOTS:-16}
W="$D/work/diploid_cmap"; mkdir -p "$W" "$D/logs"
ln -sf "$DIPLOID_FASTA" "$W/diploid.fa"
if [[ ! -s "$W/diploid_NTBSPQI_0kb_0labels.cmap" ]]; then
  perl "$FA2CMAP" -i "$W/diploid.fa" -e NtBspQI:GCTCTTC 1 -o "$W" > "$D/logs/fa2cmap_diploid.stdout.log" 2> "$D/logs/fa2cmap_diploid.stderr.log"
fi
export PYTHONPATH="$BIONANO_SOLVE_DIR/bionano_packages/pybionano/src:$BIONANO_SOLVE_DIR/bionano_packages/lohdetection/src:$BIONANO_SOLVE_DIR/bionano_packages/svconfmodels/src:$BIONANO_SOLVE_DIR/bionano_packages/VCFConverter/src:${PYTHONPATH:-}"
for run in irys_default:optArguments_nonhaplotype_irys.xml irys_multimatch:optArguments_nonhaplotype_irys_multimatch.xml; do
  name=${run%%:*}; xml=${run#*:}
  OUT="$D/work/align_${name}"
  if [[ ! -s "$OUT/alignref/Molecules_Assembled.xmap" ]]; then
    rm -rf "$OUT"; mkdir -p "$OUT"
    "$BNPY" "$RUN_CHARACTERIZE" -t "$REFALIGNER" -r "$W/diploid_NTBSPQI_0kb_0labels.cmap" \
      -q "$BIONANO_ASSEMBLED_CMAP" -p "$PIPE_DIR" -o "$OUT" -a "$D/config/$xml" -n "$THREADS" \
      > "$D/logs/align_${name}.stdout.log" 2> "$D/logs/align_${name}.stderr.log"
  fi
done
echo "done $(date)"
