#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N om27_refmap
#$ -q all.q
#$ -pe smp 1
#$ -cwd
# In-silico SpeI (A^CTAGT) digest of the concatenated diploid assembly (46 contigs) -> Maligner maps.
set -Eeuo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation/config/paths.env
W=$ANALYSIS_DIR/work/refmap; mkdir -p $W
python3 $ANALYSIS_DIR/scripts/make_spei_maligner_maps.py --fasta "$DIPLOID_FASTA" --out $W/diploid.SpeI.maligner.maps \
  --motif ACTAGT --cut-offset 1 --summary-json $W/diploid.SpeI.summary.json
# 1 kb smoothing (merge fragments < 1 kb), identical to 09 (OpGen does not resolve sub-kb fragments)
python3 $ANALYSIS_DIR/scripts/make_spei_maligner_maps.py --fasta "$DIPLOID_FASTA" --out $W/diploid.SpeI.smooth1k.maligner.maps \
  --motif ACTAGT --cut-offset 1 --smooth-min-bp 1000 --summary-json $W/diploid.SpeI.smooth1k.summary.json
# query molecules: all records, 1 kb smoothing as for the reference
M=$ANALYSIS_DIR/work/molecules; mkdir -p $M
python3 $ANALYSIS_DIR/scripts/convert_opgen_maps_to_maligner.py --input "$OPGEN_MOLECULE_MAPS" --out $M/opgen.all.SpeI.smooth1k.maligner.maps \
  --min-fragments 2 --smooth-min-bp 1000 --summary-json $M/opgen.all.smooth1k.summary.json
