#!/bin/bash
# Align the family queries (01_family_queries.py) to every haplotype of six T2T assemblies and to GRCh38 (check against GENCODE).
# minimap2 2.31, splice:hq, secondary alignments kept (-N 2000 -p 0.2). Output: work/paf/<assembly>.paf
exec </dev/null
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); R=$(cd "$A/../../../.." && pwd); G=$R/Resources/ReferenceGenome; F=$R/Results/KOREF_Assembly/Final_Assembly
MM=/path/to/conda/envs/ribotin/bin/minimap2; Q=$A/work/family_queries.fa; O=$A/work/paf; mkdir -p $O
declare -A ASM=(
 [KOREF1_pat]=$F/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta [KOREF1_mat]=$F/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta
 [CN1_pat]=$G/CN1/CN1_pat.v1.0.1.fasta [CN1_mat]=$G/CN1/CN1_mat.v1.0.1.fasta
 [YAO_pat]=$G/T2T_YAO/T2T_Yao_pat_v2.0.fasta [YAO_mat]=$G/T2T_YAO/T2T_Yao_mat_v2.0.fasta
 [HG002_pat]=$G/HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna [HG002_mat]=$G/HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna
 [I002C_pat]=$G/I002C/I002C_Paternal_v0.7.fasta [I002C_mat]=$G/I002C/I002C_Maternal_v0.7.fasta
 [CHM13]=$G/CHM13/chm13v2.0.fa [GRCh38]=$G/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa)
$MM --version
for n in "${!ASM[@]}"; do
  ( $MM -cx splice:hq --eqx -N 2000 -p 0.2 --secondary=yes -t 24 "${ASM[$n]}" $Q > $O/$n.paf.tmp 2> $O/$n.log && mv $O/$n.paf.tmp $O/$n.paf && echo "done $n $(date +%T)" ) &
done
wait; ls -la $O/*.paf | wc -l; echo MAP_DONE
