#!/bin/bash
# GCI-filtered read depth (per base) of the paternal haplotype at the three example loci, averaged in 100-bp steps (200 bp at HSat2, 40 bp at the chromosome end).
cd "$(dirname "$0")/.."; G=/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result/Hap1/GCI_Result.hap1.HiFi_ONT.Winnowmap2_Minimap2.triobin_p0a
for t in hifi nano; do zcat ${G}_$t.depth.gz | awk -v t=$t 'BEGIN{OFS="\t"; c["chr6"]="LPA 160300000 160430000 100"; c["chr1"]="HSat2 136150000 136560000 200"; c["chrY"]="end 0 24000 40"; for(k in c){split(c[k],a," "); N[k]=a[1]; A[k]=a[2]; B[k]=a[3]; S[k]=a[4]}}
/^>/{k=substr($0,2); p=0; on=(k in c); s=0; n=0; next} on{p++; if(p>A[k]&&p<=B[k]){s+=$1; n++; if(n==S[k]){print N[k],k,p-n,p,t,s/n; s=0; n=0}}}' > results/depth_$t.tsv & done; wait; wc -l results/depth_*.tsv
