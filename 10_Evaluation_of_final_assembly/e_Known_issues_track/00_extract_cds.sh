#!/bin/bash
# CDS intervals with gene name and biotype (released annotation v1.1, with the curated labels; until 2026-12-20 this read the liftoff_final GFF3 from before the curation) -> work/cds_hap{1,2}.bed ; gene table -> work/gene_hap{1,2}.bed
set -euo pipefail
h=$1; O=$(cd "$(dirname "$0")/.." && pwd)
G=$O/../../docs/revision_R1/ZENODO_KOREF1_release/release/annotation/genes/KOREF1_HAP$h.genes.gff3.gz
export LC_ALL=C TMPDIR=$O/work
awk -F'\t' -v O=$O -v h=$h '
function at(k,  m){ if (match($9, "(^|;)" k "=[^;]*")) { m=substr($9,RSTART,RLENGTH); sub(/^;?[^=]*=/,"",m); return m } return "." }
$3=="CDS"||$3=="gene" { b=at("gene_biotype"); if(b=="."||b=="N/A") b=at("gene_type"); n=at("source_gene_common_name"); if(n=="."||n=="N/A"||n=="nan") n=at("gene_name"); tb=at("transcript_biotype"); if(tb==".") tb=at("transcript_type");
  print $1"\t"$4-1"\t"$5"\t"n"\t"b"\t"at("gene_id")"\t"($3=="CDS"?tb:".") > (O "/work/" ($3=="CDS"?"cds":"gene") "_hap" h ".raw") }' <(zcat "$G")
for t in cds gene; do sort -u -k1,1 -k2,2n -k3,3n -k4 $O/work/${t}_hap$h.raw > $O/work/${t}_hap$h.bed; rm $O/work/${t}_hap$h.raw; done
wc -l $O/work/{cds,gene}_hap$h.bed
