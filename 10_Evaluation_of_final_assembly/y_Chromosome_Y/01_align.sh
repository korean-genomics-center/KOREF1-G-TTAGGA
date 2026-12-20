#!/bin/bash
# Align neighbouring chrY assemblies (rows of the figure) and the CHM13 gene transcripts to each of the four.
# Usage: 01_align.sh ; runs in the analysis folder. Needs minimap2 2.29, samtools, gffread.
set -euo pipefail
cd "$(dirname "$0")/.."
R=${KOREF_ROOT:-/path/to/KOREF}
MM=$R/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2
ST=/path/to/conda/envs/wgbs/bin/samtools; GR=/path/to/conda/envs/ortholog_cds/bin/gffread
Q=$R/KOREF_TTAGGA/Results/KOREF_Genomics/Haplogroup_Phylogeny/chrY/01_query_chrY; C=$R/Resources/ReferenceGenome/CHM13
for s in KOREF1 T2T_Yao CN1; do sed "1s/.*/>$s/" $Q/${s}_chrY.fa > work/$s.fa; done
$ST faidx $C/chm13v2.0.fa chrY | sed '1s/.*/>CHM13/' > work/CHM13.fa
for s in KOREF1 T2T_Yao CN1 CHM13; do $ST faidx work/$s.fa; done
# upper row = target, lower row = query
# only the sequence proximal to the Yq12 heterochromatin: its satellite arrays have no one-to-one alignment. Coordinates stay those of the full chromosome.
D=../../manuscript/publication/Figures/Supplementary/_data/chrY_seqcls
for s in KOREF1 T2T_Yao CN1 CHM13; do e=$(awk -F'\t' '$4 ~ /^HET/ {print $2; exit}' $D/$s.seqcls.bed); $ST faidx work/$s.fa $s:1-$e | sed "1s/.*/>$s/" > work/$s.prox.fa; done
for p in "KOREF1 T2T_Yao" "T2T_Yao CN1" "CN1 CHM13"; do set -- $p; $MM -cx asm10 --eqx -t 32 work/$1.prox.fa work/$2.prox.fa > work/$1.$2.paf & done
# transcripts of the ampliconic and single-copy protein-coding genes of CHM13 chrY
awk -F'\t' '$1=="chrY"' $C/Gene_Annotation/chm13v2.0_RefSeq_Liftoff_v5.2.gff3 > work/chrY.gff3
sed '1s/.*/>chrY/' work/CHM13.fa > work/chrY_ref.fa; $GR -g work/chrY_ref.fa -x work/cds.fa --table gene_name,gene_biotype -C work/chrY.gff3 -o work/cds.gff3
wait; wc -l work/*.paf; grep -c '>' work/cds.fa
