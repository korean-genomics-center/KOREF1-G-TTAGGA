#!/bin/bash
# Map gap flanks to the final assembly of the SAME haplotype (hap1 -> hap1.Reordered, hap2 -> hap2.Reordered).
# The two haplotypes are near-identical over much of the genome, so mapping to the diploid FASTA gives MAPQ 0;
# a diploid run is kept only as a cross-check (flanks.vs_diploid.paf).
exec </dev/null
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
FA=$KA/Final_Assembly
DIP=$KA/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta
W=$L/work/flanks; mkdir -p $W
$PY $L/scripts/03_extract_flanks.py 10000,50000,200000
for h in hap1 hap2; do
  awk -v h="$h" '/^>/{p=(index($0,">"h"_")==1)} p' $W/flanks.fa > $W/flanks.$h.fa
  $MM2 -x asm5 -c --secondary=yes -N 10 -p 0.5 -t 64 -I 8G $FA/FinalASM.KOREF_S1.Trio_Specific.$h.Reordered.fasta \
       $W/flanks.$h.fa > $W/flanks.$h.vs_final_$h.paf 2> $W/minimap2.$h.log
done
cat $W/flanks.hap1.vs_final_hap1.paf $W/flanks.hap2.vs_final_hap2.paf > $W/flanks.vs_final.paf
$MM2 -x asm5 -c --secondary=yes -N 10 -p 0.5 -t 64 -I 8G $DIP $W/flanks.fa > $W/flanks.vs_diploid.paf 2> $W/minimap2.diploid.log
echo mapped $(wc -l < $W/flanks.vs_final.paf)
