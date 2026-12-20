#!/bin/bash
# Submit the NEW hap-mer chain for one k (run on the head node, not via qsub).
# Usage: 09_submit_new.sh <k> [hold_jid]
#   NEW_k<k>_HiFi_auto : raw-read parental DBs (count>=2) + child HiFi, Merqury auto cutoffs   (primary set)
#   NEW_k<k>_HiFi_par1 : same, parent-only cutoff >1 (= keep every parental k-mer seen >=2x) (cutoff sensitivity)
#   eval NEW_k<k>      : Merqury trio evaluation of the FINAL assembly with NEW_k<k>_HiFi_auto hap-mers
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/24_Hapmer_Regeneration/config/env.sh
k=$1; hold=${2:-}
L=$D/logs; H=$D/work/hapmers
PAT=$D/work/meryl/parents/pat_KOREF-S1P.k$k.meryl; MAT=$D/work/meryl/parents/mat_KOREF-S1M.k$k.meryl
eval CHILD=\$CHILD_HIFI_K$k
hj() { [ -n "$1" ] && echo "-hold_jid $1" || true; }
VARS="PARCACHE=$H/parents_new_k$k,SHRDCACHE=$H/shrd_new_k${k}_HiFi"
a=$(qsub -terse $(hj "$hold") -N HM24_hm_k${k}_auto -pe smp 8 -v $VARS -o $L/hm_NEW_k${k}_HiFi_auto.out -e $L/hm_NEW_k${k}_HiFi_auto.err \
    $D/scripts/03_hapmers.sh $H/NEW_k${k}_HiFi_auto $PAT $MAT $CHILD auto auto)
b=$(qsub -terse -hold_jid $a -N HM24_hm_k${k}_par1 -pe smp 8 -v $VARS -o $L/hm_NEW_k${k}_HiFi_par1.out -e $L/hm_NEW_k${k}_HiFi_par1.err \
    $D/scripts/03_hapmers.sh $H/NEW_k${k}_HiFi_par1 $PAT $MAT $CHILD 1 auto)
e=$(qsub -terse -hold_jid $a -N HM24_eval_NEWk$k -pe smp 8 -o $L/eval_NEW_k$k.out -e $L/eval_NEW_k$k.err \
    $D/scripts/04_trio_eval.sh $D/work/eval/NEW_k$k $H/NEW_k${k}_HiFi_auto/mat.hapmer.meryl $H/NEW_k${k}_HiFi_auto/pat.hapmer.meryl KOREF1_FinalASM.hapmerNEW.k$k $k $CHILD)
printf "%s\tHM24_hm_k${k}_auto\n%s\tHM24_hm_k${k}_par1\n%s\tHM24_eval_NEWk$k\n" $a $b $e | tee -a $L/job_ids.txt
