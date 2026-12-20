#!/usr/bin/env bash
# All Iso-Seq FLNC reads (blood 2018, blood 2023, B-cell line 2018) aligned to the GRCh38 primary assembly with the settings used for T2T-CHM13 and KOREF1 (same settings).
set -euo pipefail
R=${KOREF_ROOT:-/path/to/KOREF}; A=$(cd "$(dirname "$0")/.." && pwd); W=$A/work
I=$R/20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects/rna_isoseq/p1-isoseq-allelic-koref-diploid-v1/fastq; G=$R/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa
PY=${PYTHON:-/path/to/conda/bin/python3}; MM=${MINIMAP2:-/path/to/conda/envs/ribotin/bin/minimap2}
for s in blood_2018 blood_2023 cellline_2018; do
  $MM -t 48 -ax splice:hq -uf --secondary=no --cs $G $I/$s.flnc.fastq.gz > $W/$s.grch38.sam
  $PY -c "import pysam,sys; b=sys.argv[1]; pysam.sort('-@','8','-o',b+'.bam',b+'.sam'); pysam.index(b+'.bam')" $W/$s.grch38
  rm $W/$s.grch38.sam
done
