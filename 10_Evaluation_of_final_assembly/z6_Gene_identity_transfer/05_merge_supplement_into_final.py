#!/usr/bin/env python3
"""05_merge_supplement_into_final.py — build the FINAL KOREF1 annotation by
replacing each ULC (unknown_likely_coding) gene's records in the CAT liftoff_final
gff3 with its ULC-ortholog-supplement records (renamed gene, curated biotype).
Every feature line in both GFFs carries gene_id=; we drop liftoff_final lines whose
gene_id is in the supplement set and append the supplement records in place.
  out: 05_merged_final/KOREF1_ASM_Hap{1,2}.CAT_liftoff_ULCsupplement.final.gff3
"""
import re, sys, os
BASE="/path/to/KOREF/Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation"
FINAL={"hap1":"/path/to/KOREF/Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_Hap1.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3",
       "hap2":"/path/to/KOREF/Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/KOREF1_ASM_Hap2.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3"}
SUP={"hap1":f"{BASE}/04_supplemented_gff/KOREF1_ASM_Hap1.ULC_ortholog_supplement.gff3",
     "hap2":f"{BASE}/04_supplemented_gff/KOREF1_ASM_Hap2.ULC_ortholog_supplement.gff3"}
OUTDIR=f"{BASE}/05_merged_final"; os.makedirs(OUTDIR,exist_ok=True)
gid_re=re.compile(r'gene_id=([^;]+)')

for hap in ("hap1","hap2"):
    # 1) supplement gene_ids + all supplement lines
    sup_gids=set(); sup_lines=[]
    for line in open(SUP[hap]):
        if line.startswith("#"): continue
        sup_lines.append(line)
        c=line.split("\t")
        if len(c)>=9 and c[2]=="gene":
            m=gid_re.search(c[8]);
            if m: sup_gids.add(m.group(1))
    # 2) stream liftoff_final, drop records of supplemented gene_ids
    out=f"{OUTDIR}/KOREF1_ASM_{hap.capitalize()}.CAT_liftoff_ULCsupplement.final.gff3"
    kept=dropped=0; headers=[]
    with open(out,"w") as o:
        for line in open(FINAL[hap]):
            if line.startswith("#"): o.write(line); continue
            c=line.split("\t")
            if len(c)<9: o.write(line); continue
            m=gid_re.search(c[8]); g=m.group(1) if m else None
            if g in sup_gids: dropped+=1; continue
            o.write(line); kept+=1
        # 3) append supplement records
        o.write(f"### ULC ortholog supplement merged ({len(sup_gids)} genes) ###\n")
        for line in sup_lines: o.write(line)
    print(f"{hap}: supplemented genes {len(sup_gids)}, dropped old lines {dropped}, kept {kept}, +sup lines {len(sup_lines)} -> {out}")
