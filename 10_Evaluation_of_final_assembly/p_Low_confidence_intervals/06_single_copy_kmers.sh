#!/bin/bash
# 31-mers that occur exactly once in the diploid assembly (both haplotypes, released FASTA), located on the three short arms of Figure 18.
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); U=$A/../../docs/revision_R1/ZENODO_KOREF1_release/upload; B=/path/to/conda/envs/ribotin/bin; T=${1:?temporary directory}
cd "$T"
$B/meryl count k=31 threads=64 memory=200 output dip.meryl "$U"/KOREF1_HAP1.fa.gz "$U"/KOREF1_HAP2.fa.gz
$B/meryl equal-to 1 output uniq.meryl dip.meryl
$B/samtools faidx "$A"/work/parms.fa chr13_Hap1:1-5908600 chr15_Hap1:1-6025186 chr22_Hap1:1-9962898 > three.fa
$B/meryl-lookup -bed -sequence three.fa -mers uniq.meryl -output uniq.bed
cp uniq.bed "$A"/work/single_copy31.bed
