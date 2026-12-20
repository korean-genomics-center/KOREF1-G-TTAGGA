#!/usr/bin/env bash
# Molecule-level alignment of deduplicated Bionano single-molecule maps (refineFinal1 *_q.cmap)
# to the in-silico Nt.BspQI diploid CMAP, with Solve 3.8.3.1 RefAligner.
# Parameters = optArguments_nonhaplotype_irys.xml <alignmolvref> stage (incl. alignmolCommon + postAutonoise),
# with the noise parameters estimated for THIS dataset (taken from the legacy refineFinal1 command line
# in the CMAP headers: -FP 1.6 -FN 0.15 -sd 0.10 -sf 0.25 -res 3.5 -resSD 0.75), placed before the stage flags
# so that the stage's own -sf 0.25 -sd 0.11 override them exactly as in Solve.
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 32
#$ -N om26_molaln
set -Eeuo pipefail
D=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation
source "$D/config/paths.env"
T=${NSLOTS:-32}
OUT="$D/work/molecules/aln"; mkdir -p "$OUT"
NOISE=(-FP 1.6 -FN 0.15 -sd 0.10 -sf 0.25 -sr 0.03 -res 3.5 -resSD 0.75)
ALIGNMOLVREF=(-T 1e-9 -S 0.1
  -nosplit 2 -biaswt 0.0 -biaswtEnd 0.0 -biaswtOutlier 0.0 -res 3.4 -resSD 0.75 -extend 1 -BestRef 1 -BestRefPV 1
  -maptype 0 -PVres 2 -PVendoutlier -AlignRes 1.5 -hashrange 1 -HSDrange 1.0 -hashoffset 1 -hashMultiMatch 30 5 3
  -hashbest 3 -insertThreads 4 -finalsort-sitesdec -RAmem 3 300 -f
  -MinSD_Mult 0.5 -maxsites 200 -maxSiteDensity 30 -MinFN 0.1 -MinFP 2.0 -MinSD 0.0 -MinSR 0.02 -MaxSF 0.15 -MaxSD 0.12
  -MaxSR 0.03 -MinRes 2.0 -MinResSD 0.8
  -outlier 0.0001 -endoutlier 0.0001 -sf 0.25 -sd 0.11 -minsites 9 -BestRef 0 -BestRefWT 1 -MultiMatches 10
  -hashgen 5 3 2.4 1.4 0.05 5.0 1 1 3 -hash -hashdelta 14 10 24 -mres 0.9 -hashGC 300 -hashT2 1 -insertThreads 4
  -nostat -rres 1.05 -maxmem 128 -maxvirtmem 0)
if [[ ! -s "$OUT/molecules.xmap" ]]; then
  "$REFALIGNER" -ref "$D/work/diploid_cmap/diploid_NTBSPQI_0kb_0labels.cmap" -i "$D/work/molecules/molecules_dedup.cmap" \
    -o "$OUT/molecules" -stdout -stderr -maxthreads "$T" "${NOISE[@]}" "${ALIGNMOLVREF[@]}" \
    > "$D/logs/05_align_molecules.stdout.log" 2> "$D/logs/05_align_molecules.stderr.log"
fi
echo "done $(date)"
