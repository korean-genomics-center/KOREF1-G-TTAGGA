#!/bin/bash
# The two gene models with no reference alignment (KOREF1_ASM_G0061361, paternal chr6; KOREF1_ASM_G0037802, maternal chr19):
# 1) align each to every T2T haplotype, CHM13 and GRCh38.p14 including the alternative haplotypes (minimap2 asm20, secondary alignments kept)
# 2) MHC class II genes (GENCODE v49, primary chr6 and the alternative haplotype GL000253.2) aligned to chr6:32.3-32.9 Mb of both KOREF1 haplotypes
# 3) HLA-DRB4 (GL000253.2) and HLA-DRB5 (primary chr6) gene sequences aligned to every assembly, to see which DR haplotype carries the chr6 model
# Output: work/unaligned/<model>.<assembly>.paf, work/unaligned/mhc_genes.hap{1,2}.paf, work/unaligned/mhc_genes.ref.tsv
exec </dev/null
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); R=$(cd "$A/../../../.." && pwd); G=$R/Resources/ReferenceGenome; F=$R/Results/KOREF_Assembly/Final_Assembly; GC=$G/GRCh38/GENCODE_v49
U=$A/../13_NovelGenes/09_ulc_ortholog_annotation/00_query; MM=/path/to/conda/envs/ribotin/bin/minimap2; SAM=/path/to/conda/envs/ribotin/bin/samtools
O=$A/work/unaligned; mkdir -p $O
cp $U/G0061361.fa $O/G0061361.fa; $SAM faidx $U/ulc_gene_regions.fa hap2__KOREF1_ASM_G0037802 > $O/G0037802.fa
# MHC class II genes
awk -F'\t' '$3=="gene" && (($1=="chr6" && $4>32400000 && $5<32700000) || ($1=="GL000253.2")) && $9~/gene_name=(HLA-D[A-Z0-9]+|PRKRA);/' $GC/gencode.v49.primary_assembly.annotation.gff3 $GC/gencode.v49.chr_patch_hapl_scaff.annotation.gff3 \
  | awk -F'\t' '{match($9,/gene_name=[^;]+/); print $1"\t"$4"\t"$5"\t"substr($9,RSTART+10,RLENGTH-10)"\t"$7}' | sort -u > $O/mhc_genes.ref.tsv
: > $O/mhc_genes.fa
while IFS=$'\t' read c s e g st; do $SAM faidx $GC/GRCh38.p14.genome.fa "$c:$s-$e" | sed "1s/.*/>$g|$c:$s-$e/" >> $O/mhc_genes.fa; done < <(awk '$1=="chr6" || $1=="GL000253.2"' $O/mhc_genes.ref.tsv)
awk '/^>/{p=($0 ~ /^>HLA-DRB4[|]GL000253/ || $0 ~ /^>HLA-DRB5[|]chr6/)} p' $O/mhc_genes.fa > $O/drb45.fa
declare -A ASM=(
 [KOREF1_pat]=$F/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta [KOREF1_mat]=$F/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta
 [CN1_pat]=$G/CN1/CN1_pat.v1.0.1.fasta [CN1_mat]=$G/CN1/CN1_mat.v1.0.1.fasta [YAO_pat]=$G/T2T_YAO/T2T_Yao_pat_v2.0.fasta [YAO_mat]=$G/T2T_YAO/T2T_Yao_mat_v2.0.fasta
 [HG002_pat]=$G/HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna [HG002_mat]=$G/HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna
 [I002C_pat]=$G/I002C/I002C_Paternal_v0.7.fasta [I002C_mat]=$G/I002C/I002C_Maternal_v0.7.fasta [CHM13]=$G/CHM13/chm13v2.0.fa [GRCh38_p14]=$GC/GRCh38.p14.genome.fa)
for n in "${!ASM[@]}"; do
  ( cat $O/G0061361.fa $O/G0037802.fa $O/drb45.fa | $MM -cx asm20 --secondary=yes -N 20 -t 24 "${ASM[$n]}" - > $O/models.$n.paf 2> $O/models.$n.log ) &
done
for h in 1 2; do $SAM faidx $F/FinalASM.KOREF_S1.Trio_Specific.hap$h.Reordered.fasta chr6:32300000-32900000 > $O/mhc.hap$h.fa; $MM -cx asm20 --secondary=yes -N 5 $O/mhc.hap$h.fa $O/mhc_genes.fa > $O/mhc_genes.hap$h.paf 2>/dev/null; done
wait; echo UNALIGNED_DONE
