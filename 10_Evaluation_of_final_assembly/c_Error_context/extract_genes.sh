#!/bin/bash
# COPY of manuscript/publication/Tables/Supplementary/scripts/extract_genes.sh (unchanged logic)
# Extract gene features from the ULC-supplemented final GFF3 into a compact BED:
# chrom  start0  end  gene_name  gene_biotype
set -euo pipefail
GFF="$1"; OUT="$2"
awk -F'\t' '$3=="gene"{
  attr=$9; name="."; bt=".";
  n=split(attr,a,";");
  for(i=1;i<=n;i++){
    if(a[i]~/^gene_name=/)   name=substr(a[i],11);
    if(a[i]~/^gene_biotype=/) bt=substr(a[i],14);
    if(a[i]~/^gene_type=/)    bt=substr(a[i],11);
  }
  if(name=="."){ for(i=1;i<=n;i++){ if(a[i]~/^Name=/){name=substr(a[i],6); break} } }
  if(name=="."){ for(i=1;i<=n;i++){ if(a[i]~/^gene_id=/){name=substr(a[i],9); break} } }
  print $1"\t"($4-1)"\t"$5"\t"name"\t"bt
}' "$GFF" > "$OUT"
echo "done $OUT lines=$(wc -l < "$OUT")"
