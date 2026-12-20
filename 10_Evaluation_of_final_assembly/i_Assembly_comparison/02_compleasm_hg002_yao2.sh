#!/bin/bash
# compleasm v0.2.7, primates_odb12: same version and options as Results/.../Compleasm_Evaluation (KOREF1, CHM13, YAO v1.1, CN1, I002C)
set -uo pipefail
R=/path/to/KOREF
K=$R/Resources/Tools/Compleasm/Compleasm_v0.2.7/compleasm_kit
G=$R/Resources/ReferenceGenome
O=$(cd "$(dirname "$0")/.." && pwd)/results/compleasm
PY=/path/to/conda/bin/python3
run() { mkdir -p $O/$1; $PY $K/compleasm.py run -a $2 -o $O/$1 -t 16 -l primates -L $K/mb_downloads --miniprot_execute_path $K/miniprot --hmmsearch_execute_path $K/hmmsearch > $O/$1.log 2>&1; echo "$1 exit $?"; }
run HG002_v1.1_mat $G/HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna &
run HG002_v1.1_pat $G/HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna &
run YAO_v2.0_mat $G/T2T_YAO/T2T_Yao_mat_v2.0.fasta &
run YAO_v2.0_pat $G/T2T_YAO/T2T_Yao_pat_v2.0.fasta &
wait
for f in $O/*/summary.txt; do echo "## $f"; cat $f; done
