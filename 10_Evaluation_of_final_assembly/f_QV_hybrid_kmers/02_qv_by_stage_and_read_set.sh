#!/bin/bash
#$ -S /bin/bash
#$ -q all.q
#$ -N KOREF28_QV_BY_STAGE
#$ -t 1-2
#$ -tc 2
#$ -pe smp 24
#$ -l h_vmem=5G
#$ -j y
#$ -o /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/sge
# Raw-read QV of every polishing stage (config/stages.tsv, 15 points incl. S14_FINAL), task 1 k21, task 2 k31.
# Same procedure as the PGP1 lineage QV job (PGP1 docs/denovo_v2_assembly/226), so KOREF and PGP1 are measured alike:
# 1 read sets: hifi = hifi_raw, illumina = illumina_raw (all k-mers);
#   hybrid_gt1 = union-sum [greater-than 1 hifi] [greater-than 1 illumina] (Hansen et al. 2026 recipe; headline);
#   hybrid_all = union-sum hifi illumina (no count filter).
# 2 per stage and haplotype: meryl count of the FASTA; total t = "present"
# 3 ALLASM = union of all stage DBs; each read set intersected with ALLASM (meryl intersect keeps the read count)
# 4 per stage, haplotype, read set: e = "present" of [difference asm reduced] (assembly multiplicity), distinct errors;
#   QV = -10 log10(1 - (1 - e/t)^(1/k)) (Merqury 1.4.1)
# 5 S14_FINAL: merqury.sh with every full read set (completeness; QV cross-check)
# 6 diagnostics on S14_FINAL (hap1 + hap2): illumina-absent k-mers in hifi (count histogram), hybrid_gt1-absent k-mers
#   in hifi; per step and haplotype: illumina-absent k-mers new / removed, and of those the hifi-absent ones.
# Output: work/qv/k<k>/{point_counts.tsv, final_merqury/<set>/, diagnostics/, DONE}
set -euo pipefail
source /path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/28_QV_RawReads_k21_k31/config/env.sh
T=${NSLOTS:-24}; export OMP_NUM_THREADS=$T
i=${SGE_TASK_ID:?}; K=$( (( i == 1 )) && echo 21 || echo 31 )
HDB=$W/read_dbs/hifi_raw.k$K.meryl; IDB=$W/read_dbs/illumina_raw.k$K.meryl
test -e $HDB.DONE; test -e $IDB.DONE
LABS=(); FA1=(); FA2=()
while IFS=$'\t' read -r o lab f1 f2; do LABS+=($lab); FA1+=($f1); FA2+=($f2); done < <(/usr/bin/awk 'NR > 1' $A/config/stages.tsv)
for f in "${FA1[@]}" "${FA2[@]}"; do test -s $f; done
Q=$W/qv/k$K; test ! -e $Q/DONE; mkdir -p $Q/read_sets $Q/asm $Q/reduced $Q/final_merqury $Q/diagnostics; cd $Q
echo "start $(date -Is) host=$(hostname) job ${JOB_ID:-local}.$i k$K stages=${#LABS[@]}"
stat_of() { meryl statistics "$1" 2> /dev/null | /usr/bin/awk -v w="$2" '$1 == w && !f {print $2; f = 1}'; }
# 1. read sets
ln -sfn $HDB read_sets/hifi.meryl; ln -sfn $IDB read_sets/illumina.meryl
[[ -s read_sets/hybrid_all.meryl/merylIndex ]] || { rm -rf read_sets/hybrid_all.meryl; meryl union-sum threads=$T output read_sets/hybrid_all.meryl read_sets/hifi.meryl read_sets/illumina.meryl > /dev/null 2>&1; }
[[ -s read_sets/hybrid_gt1.meryl/merylIndex ]] || { rm -rf read_sets/hybrid_gt1.meryl; meryl union-sum threads=$T output read_sets/hybrid_gt1.meryl [greater-than 1 read_sets/hifi.meryl] [greater-than 1 read_sets/illumina.meryl] > /dev/null 2>&1; }
SETS=(hifi illumina hybrid_gt1 hybrid_all)
for s in "${SETS[@]}"; do test -s read_sets/$s.meryl/merylIndex; printf '%s\tdistinct\t%s\tpresent\t%s\n' $s "$(stat_of read_sets/$s.meryl distinct)" "$(stat_of read_sets/$s.meryl present)"; done | tee read_sets/statistics.tsv
# 2. assembly k-mers
ALL=()
for n in "${!LABS[@]}"; do for h in hap1 hap2; do
  a=asm/${LABS[$n]}.$h.meryl; f=$( [[ $h == hap1 ]] && echo ${FA1[$n]} || echo ${FA2[$n]} )
  [[ -s $a/merylIndex ]] || { rm -rf $a; meryl count k=$K threads=$T output $a $f > /dev/null 2>&1; }
  ALL+=($a); done; done
[[ -s asm/ALLASM.meryl/merylIndex ]] || { rm -rf asm/ALLASM.meryl; meryl union threads=$T output asm/ALLASM.meryl "${ALL[@]}" > /dev/null 2>&1; }
# 3. reduced read sets
for s in "${SETS[@]}"; do
  [[ -s reduced/$s.meryl/merylIndex ]] || { rm -rf reduced/$s.meryl; meryl intersect threads=$T output reduced/$s.meryl read_sets/$s.meryl asm/ALLASM.meryl > /dev/null 2>&1; }
done
# 4. errors per stage, haplotype, read set
printf 'k\tstage\thaplotype\tread_set\ttotal_kmers\terror_kmers\terror_kmers_distinct\n' > point_counts.tsv
for lab in "${LABS[@]}"; do for h in hap1 hap2; do
  t=$(stat_of asm/$lab.$h.meryl present)
  for s in "${SETS[@]}"; do
    meryl difference threads=$T output tmp_err.meryl asm/$lab.$h.meryl reduced/$s.meryl > /dev/null 2>&1
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $K $lab $h $s $t "$(stat_of tmp_err.meryl present)" "$(stat_of tmp_err.meryl distinct)" >> point_counts.tsv
    rm -rf tmp_err.meryl
  done; done; done
# 5. final: merqury.sh with each full read set
F=${LABS[-1]}
for s in "${SETS[@]}"; do
  D=final_merqury/$s; [[ -s $D/final.$s.qv && -s $D/final.$s.completeness.stats ]] && continue
  rm -rf $D.partial; mkdir -p $D.partial; cd $D.partial
  ln -s ${FA1[-1]} final.hap1.fasta; ln -s ${FA2[-1]} final.hap2.fasta; ln -s $(readlink -f $Q/read_sets/$s.meryl) $s.meryl
  merqury.sh $s.meryl final.hap1.fasta final.hap2.fasta final.$s > merqury.stdout 2> merqury.stderr
  test -s final.$s.qv; test -s final.$s.completeness.stats
  rm -rf ./*.meryl final.hap1.meryl final.hap2.meryl; cd $Q; rm -rf $D; mv $D.partial $D
done
# 6. diagnostics
[[ -s diagnostics/final_both.meryl/merylIndex ]] || meryl union threads=$T output diagnostics/final_both.meryl asm/$F.hap1.meryl asm/$F.hap2.meryl > /dev/null 2>&1
meryl difference threads=$T output diagnostics/illumina_absent.meryl diagnostics/final_both.meryl reduced/illumina.meryl > /dev/null 2>&1
meryl intersect threads=$T output diagnostics/illumina_absent_in_hifi.meryl reduced/hifi.meryl diagnostics/illumina_absent.meryl > /dev/null 2>&1
meryl histogram diagnostics/illumina_absent_in_hifi.meryl > diagnostics/illumina_absent_in_hifi.hifi_count.hist 2> /dev/null
meryl difference threads=$T output diagnostics/hybrid_gt1_absent.meryl diagnostics/final_both.meryl reduced/hybrid_gt1.meryl > /dev/null 2>&1
meryl intersect threads=$T output diagnostics/hybrid_gt1_absent_in_hifi.meryl reduced/hifi.meryl diagnostics/hybrid_gt1_absent.meryl > /dev/null 2>&1
meryl histogram diagnostics/hybrid_gt1_absent_in_hifi.meryl > diagnostics/hybrid_gt1_absent_in_hifi.hifi_count.hist 2> /dev/null
printf 'set\tdistinct\n' > diagnostics/sizes.tsv
for x in illumina_absent illumina_absent_in_hifi hybrid_gt1_absent hybrid_gt1_absent_in_hifi; do printf '%s\t%s\n' $x "$(stat_of diagnostics/$x.meryl distinct)" >> diagnostics/sizes.tsv; done
printf 'stage\thaplotype\tillumina_absent_new\tnew_also_hifi_absent\tillumina_absent_removed\tremoved_hifi_absent\n' > diagnostics/step_new_illumina_absent.tsv
prev=""
for lab in "${LABS[@]}"; do
  for h in hap1 hap2; do
    meryl difference threads=$T output diagnostics/cur.$h.meryl asm/$lab.$h.meryl reduced/illumina.meryl > /dev/null 2>&1
    if [[ -n $prev ]]; then
      meryl difference threads=$T output diagnostics/new.meryl diagnostics/cur.$h.meryl diagnostics/prev.$h.meryl > /dev/null 2>&1
      meryl difference threads=$T output diagnostics/new_h.meryl diagnostics/new.meryl reduced/hifi.meryl > /dev/null 2>&1
      meryl difference threads=$T output diagnostics/rem.meryl diagnostics/prev.$h.meryl diagnostics/cur.$h.meryl > /dev/null 2>&1
      meryl difference threads=$T output diagnostics/rem_h.meryl diagnostics/rem.meryl reduced/hifi.meryl > /dev/null 2>&1
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' $lab $h "$(stat_of diagnostics/new.meryl distinct)" "$(stat_of diagnostics/new_h.meryl distinct)" \
        "$(stat_of diagnostics/rem.meryl distinct)" "$(stat_of diagnostics/rem_h.meryl distinct)" >> diagnostics/step_new_illumina_absent.tsv
      rm -rf diagnostics/new.meryl diagnostics/new_h.meryl diagnostics/rem.meryl diagnostics/rem_h.meryl
    fi
    rm -rf diagnostics/prev.$h.meryl; mv diagnostics/cur.$h.meryl diagnostics/prev.$h.meryl
  done; prev=$lab
done
rm -rf diagnostics/prev.*.meryl diagnostics/*absent*.meryl diagnostics/final_both.meryl
printf '%s\t%s\n' "${JOB_ID:-local}.$i" "$(date -Is)" > DONE
echo "end $(date -Is) exit 0"
