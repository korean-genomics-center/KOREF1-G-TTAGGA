#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
# Count assembly k-mers (hap1, hap2) once for the k31 evaluations (avoids concurrent writes from two 04 jobs).
# Usage: qsub -pe smp 8 11_count_asm.sh <k>
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
k=$1; mkdir -p $D/work/asm_k$k; cd $D/work/asm_k$k
for a in $ASM1 $ASM2; do b=$(basename $a .fasta); [ -s $b.meryl/merylIndex ] || meryl count k=$k threads=${NSLOTS:-8} output $b.meryl $a; done
echo end $(date)
