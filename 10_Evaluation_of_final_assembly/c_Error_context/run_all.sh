#!/bin/bash
# Rerun analysis 29 end to end. Step 0 (gene BED extraction from the 12 GB GFF3s) goes through SGE.
set -euo pipefail
cd "$(dirname "$0")"
if [ ! -s ../work/genes_hap1.bed ] || [ ! -s ../work/genes_hap2.bed ]; then
  echo "submit ../sge/extract_genes.sge first (qsub), then rerun"; exit 1; fi
python3 build_catalogue_run02.py                                   # work/catalogue_{old,run02}.tsv (+ validation of old Flagger rows)
python3 annotate_catalogue_genes.py ../work/catalogue_old.tsv ../work/old      # 619 / 1,891 (validation)
python3 annotate_catalogue_genes.py ../work/catalogue_run02.tsv ../work/run02
python3 compute_gene_context.py | tee ../logs/compute_gene_context.log
python3 build_known_issues_v2.py
python3 make_old_vs_new.py
