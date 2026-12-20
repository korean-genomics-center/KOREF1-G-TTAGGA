#!/usr/bin/env bash
# Re-align only the molecules that touch an rDNA array (any placement in rdna_molecule_alignments.tsv, built by
# 06_molecule_rdna_support.py) with the same alignmolvref parameters as 05, PLUS -MultiMatchesDelta 20 so that
# overlapping alternative placements whose offset differs by >= 20 kb (e.g. shifted by whole 45S units) are also
# reported. Used by 07_molecule_tiling.py to classify placements as offset-unique vs unit-ambiguous.
#$ -S /bin/bash
#$ -cwd
#$ -q all.q
#$ -pe smp 16
#$ -N om26_molmm
set -Eeuo pipefail
D=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation
source "$D/config/paths.env"
OUT="$D/work/molecules/aln_rdna_mm"; mkdir -p "$OUT"
ARGS=$(sed -n '/^NOISE=/,/-maxvirtmem 0)/p' "$D/scripts/05_align_molecules.sh" | tr -d '()' | sed 's/^NOISE=//; s/^ALIGNMOLVREF=//' | tr '\n' ' ')
"$REFALIGNER" -ref "$D/work/diploid_cmap/diploid_NTBSPQI_0kb_0labels.cmap" -i "$D/work/molecules/rdna_molecules.cmap" \
  -o "$OUT/molecules" -stdout -stderr -maxthreads "${NSLOTS:-16}" $ARGS -MultiMatchesDelta 20
echo "done $(date)"
