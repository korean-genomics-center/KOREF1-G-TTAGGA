#!/bin/bash
#$ -S /bin/bash
#$ -N PolEdit_verify
#$ -cwd
#$ -j y
# Read-only verification (no files written under Results/):
#  (a) Is Round8.SV_Polished_Fasta/<final> byte-identical to Test_merfin_mode/polish.polish/<...merfin_polish.polish>.fasta ?
#  (b) Total sequence length of fastas lacking a .fai (R8.SV_SNV, top-level Round4.Manual) computed by streaming.
set -euo pipefail
P=/path/to/KOREF/Results/KOREF_Assembly/Polishing/Reference_Fasta
OUT=/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/31_Polishing_EditCounts/results/verify_fasta_identity_and_lengths.tsv
echo -e "check\thap\tfile_a\tfile_b\tresult" > $OUT
for h in 1 2; do
  A=$P/Round8.SV_Polished_Fasta/PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_R8.SV.hap$h.fasta
  B=$P/Round8.SV_Polished_Fasta/Test_merfin_mode/polish.polish/PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_R8.SV.hap$h.merfin_polish.polish.fasta
  if cmp -s $A $B; then r=identical; else r=DIFFERENT; fi
  echo -e "R8SV_final_vs_merfin_polish\thap$h\t$A\t$B\t$r" >> $OUT
done
for h in 1 2; do
  for F in $P/Round8.SV_SNV_Polished_Fasta/PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_R8.SV_SNV.hap$h.fasta; do
    L=$(grep -v '^>' $F | tr -d '\n\r' | wc -c)
    echo -e "total_seq_length\thap$h\t$F\t.\t$L" >> $OUT
  done
done
echo done
