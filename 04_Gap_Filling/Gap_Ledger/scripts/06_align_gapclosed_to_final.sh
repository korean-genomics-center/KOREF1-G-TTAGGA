#!/bin/bash
# Whole-genome alignment of the gap-closed FASTA (query, = R9 output) to the final assembly of the same haplotype
# (target), used to lift gap-closed coordinates over the polishing edits (SV/SNV rounds, manual replacements).
# -K 4G loads all chromosomes in one batch so that the threads work on different chromosomes in parallel.
exec </dev/null
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
W=$L/work/liftover; mkdir -p $W
run() {
  h=$1
  [ -s $W/gapclosed_vs_final.$h.paf ] && return 0
  $MM2 -x asm5 -c --cs -t 48 -K 4G -I 8G $KA/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.$h.Reordered.fasta \
     $G/Final.Gapclosed_Assembly/CuratedGapclosedASM.KOREF_S1.Trio_Specific.UpperCase.$h.fasta \
     > $W/gapclosed_vs_final.$h.paf.tmp 2> $W/minimap2.$h.log
  mv $W/gapclosed_vs_final.$h.paf.tmp $W/gapclosed_vs_final.$h.paf
}
run hap1 & run hap2 & wait
ls $W/gapclosed_vs_final.hap1.paf $W/gapclosed_vs_final.hap2.paf >/dev/null && echo aligned
