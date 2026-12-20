#!/usr/bin/env bash
# The Iso-Seq reads of Figure 6 (those placed on the genes shown, script 01) aligned to GRCh38 with the settings used for T2T-CHM13 and KOREF1.
# Output: work/grch38.bam, work/grch38_genes.tsv (MANE Select exons, GENCODE v49)
set -euo pipefail
R=${KOREF_ROOT:-/path/to/KOREF}; A=$(cd "$(dirname "$0")/.." && pwd); W=$A/work
I=$R/20_Projects/P4_Haplotype_Multiomics/work/02_allelic_effects/rna_isoseq/p1-isoseq-allelic-koref-diploid-v1; G=$R/Resources/ReferenceGenome/GRCh38/GENCODE_v49
PY=${PYTHON:-/path/to/conda/bin/python3}; MM=${MINIMAP2:-/path/to/conda/envs/ribotin/bin/minimap2}
awk -F'\t' '$4=="KOREF1" && ($11=="APOBEC3A"||$11=="APOBEC3B"||$11=="ENSG00000305420"||$11=="GSTM1"){print $1"\t"$3}' $W/isoseq_tracking.tsv | sort -u > $W/fig6_reads.tsv
for s in blood_2018 blood_2023 cellline_2018; do
  zcat $I/fastq/$s.flnc.fastq.gz | awk -v s=$s 'BEGIN{while((getline l < "'$W'/fig6_reads.tsv")>0){split(l,a,"\t"); if(a[1]==s) k[a[2]]=1}} NR%4==1{split(substr($0,2),b,/[ \t]/); p=(b[1] in k)} p'
done > $W/fig6_reads.fastq

$MM -t 32 -ax splice:hq -uf --secondary=no --cs $G/GRCh38.primary_assembly.genome.fa $W/fig6_reads.fastq > $W/grch38.sam
$PY - $W <<'P'
import pysam, sys
pysam.sort("-o", f"{sys.argv[1]}/grch38.bam", f"{sys.argv[1]}/grch38.sam"); pysam.index(f"{sys.argv[1]}/grch38.bam")
P
rm $W/grch38.sam
zcat $G/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz | awk -F'\t' '($1=="chr22"||$1=="chr1") && $3=="exon" && /MANE_Select/' | /usr/bin/grep -E "gene_name=(APOBEC3[ABCDF]|GSTM[1-5]);" | awk -F'\t' '{match($9,/gene_name=[^;]+/); print $1"\t"$4-1"\t"$5"\t"substr($9,RSTART+10,RLENGTH-10)"\t"$7}' > $W/grch38_genes.tsv
wc -l $W/fig6_reads.tsv $W/grch38_genes.tsv; awk 'END{print NR/4, "reads"}' $W/fig6_reads.fastq
