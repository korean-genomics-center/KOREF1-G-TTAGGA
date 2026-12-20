#!/bin/bash
# Second method for the genome-wide numbers: whole chromosomes of both haplotypes against GRCh38 and CHM13 (minimap2 asm10), usage: 29_whole_genome_alignment.sh <output directory>
set -euo pipefail
R=/path/to/KOREF; Z=$R/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly; M=/path/to/conda/envs/ribotin/bin/minimap2
for h in 1 2; do
  $M -t 45 -cx asm10 --cs --secondary=no $R/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa $Z/KOREF1_HAP$h.fa.gz 2> $1/g$h.log > $1/hap$h.grch38.paf &
  $M -t 45 -cx asm10 --cs --secondary=no $R/Resources/ReferenceGenome/CHM13/chm13v2.0.fa $Z/KOREF1_HAP$h.fa.gz 2> $1/c$h.log > $1/hap$h.chm13.paf &
done; wait; echo done > $1/finished
