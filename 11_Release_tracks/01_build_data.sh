#!/bin/bash
# Builds the data part of the Zenodo record (assembly, annotation, quality control) from the final project files.
# Sources are only read. Output: ../release/. Usage: bash 01_build_data.sh [step ...]
set -euo pipefail; exec </dev/null; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); O=$D/release; T=$D/tmp; mkdir -p $O $T
R=/path/to/KOREF; A=$R/20_Projects/P1_TTAGGA_Resource/analyses
P=/path/to/KOREF/portal_release
REF=$P/releases/korefome-p0-reference-v1/assemblies; MT=$A/50_Mitochondrial_Genome/results/v2   # version 2, 2026-12-15
TRK=$P/releases/korefome-p1-annotation-tracks-v3/tracks; QC1=$P/handoffs/korefome-assembly-qc-v1/data-root/releases/korefome-assembly-qc-v1/tracks
export PATH=/path/to/conda/envs/asca/bin:$PATH
PY=/path/to/conda/bin/python3
put(){ # stdin BED (headerless) -> sorted, bgzip, tabix; $1 = output
  mkdir -p $(dirname $1); sort -S 8G -k1,1 -k2,2n -k3,3n | bgzip -@ 8 > $1; tabix -f -p bed $1; }
cpi(){ mkdir -p $(dirname $2); cp -Lf $1 $2; for x in tbi fai gzi; do [ -e $1.$x ] && cp -Lf $1.$x $2.$x; done; chmod u+w $2*; }
H(){ [ $1 = 1 ] && echo KOREF1_HAP1 || echo KOREF1_HAP2; }

assembly(){ for h in 1 2; do n=$(H $h); cpi $REF/$n/reference/reference.fa.gz $O/assembly/$n.fa.gz; done
  cpi $MT/KOREF1_MT.fa.gz $O/assembly/KOREF1_MT.fa.gz; }

genes(){ local n=$(H $1) a=$O/annotation; mkdir -p $a/genes   # curation_script only names an internal folder
  zcat $REF/$n/annotation/genes.gff3.gz | sed 's/;curation_script=[^;]*//' | bgzip -@ 8 > $a/genes/$n.genes.gff3.gz; tabix -f -p gff $a/genes/$n.genes.gff3.gz; }      # then run 09_correct_hla_names.py (HLA-DRB1, HLA-DRB3, HLA-DRB4)

annotation(){ local a=$O/annotation
  for h in 1 2; do n=$(H $h); t=$TRK/$n
    genes $h
    zcat $t/repeats/repeatmasker.bed.gz | cut -f1-11,13,14 | put $a/repeats/$n.repeatmasker.bed.gz   # column 12 (divergence) holds no values
    cpi $t/centromeres/alpha_censat.bed.gz $a/centromeric_satellite/$n.censat.bed.gz
    zcat $t/centromeres/alpha_active.bed.gz | awk 'BEGIN{FS=OFS="\t"} {$4="censat_extent"; print}' | put $a/centromeric_satellite/$n.censat_extent.bed.gz
    for k in strict:identity_gt90 broad:identity_gt70; do i=${k%%:*}; j=${k##*:}
      cpi $t/segmental_duplications/biser_$i.pairs.bedpe.gz $a/segmental_duplications/$n.sd_$j.pairs.bedpe.gz
      cpi $t/segmental_duplications/biser_$i.coverage.bed.gz $a/segmental_duplications/$n.sd_$j.merged.bed.gz; done
    cpi $t/cpg/cgi_elements.bed.gz $a/cpg_islands/$n.cpg_context.bed.gz
    zcat $t/cpg/cgi_elements.bed.gz | awk -F'\t' '$4=="CGI"' | put $a/cpg_islands/$n.cpg_islands.bed.gz
    # cCREs: one interval per element. Elements whose merged lift-over fragments span more than 1 kb are left out;
    # their fragments are in the second file, which holds every lifted fragment.
    awk 'BEGIN{FS=OFS="\t"} $3-$2<=1000{print $1,$2,$3,$5,0,".",$6,$4}' $R/Resources/ReferenceGenome/KOREF1/SCREEN/GRCh38-cCREs.KOREF1_hap$h.merged.bed | put $a/ccre/$n.ccre.bed.gz
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,$5,0,".",$6,$4}' $R/Resources/ReferenceGenome/KOREF1/SCREEN/GRCh38-cCREs.KOREF1_hap$h.bed | put $a/ccre/$n.ccre_fragments.bed.gz
  done
  cpi $MT/KOREF1_MT.genes.gff3.gz $a/genes/KOREF1_MT.genes.gff3.gz
  sed 's/^KOREF1_chrY/chrY/' $R/Results/KOREF_Genomics/Haplogroup_Phylogeny/chrY/07_chry_structure/t2t_seqcls_v3/KOREF1.seqcls.bed | put $a/chromosome_Y/KOREF1_HAP1.chrY_regions.bed.gz
  for h in 1 2; do mkdir -p $a/liftover; cp -L $R/10_Shared/14_KOREF1_Genome/chains/Chains/chain/GRCh38_to_KOREF1_hap$h.over.chain.gz $a/liftover/GRCh38_to_$(H $h).over.chain.gz; done; }

split(){ # diploid names (chrN_Hap1, chrN_Hap2, chrY, chrX) -> names of one haplotype; $1 = 1|2
  awk -v h=$1 'BEGIN{FS=OFS="\t"} /^(track|browser|#)/{next} {if($1=="chrY"){if(h!=1)next} else if($1=="chrX"){if(h!=2)next} else {if($1!~("_Hap" h "$"))next; sub(/_Hap[12]$/,"",$1)} print}'; }

qc(){ local q=$O/quality_control f=$A/02_Flagger_Secphase_Evaluation/flagger
  for h in 1 2; do n=$(H $h); s=$QC1/$n/assembly-qc
    put $q/known_issues/$n.known_issues.bed.gz < <(grep -vE '^(#|chrom|track)' $A/40_KnownIssues_Landscape/results/known_issues_v5.base_level.hap$h.bed)
    put $q/known_issues/$n.concordant_loci.bed.gz < <(grep -vE '^(#|chrom|track)' $A/22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/known_issues.hap$h.loci.bed)
    put $q/known_issues/$n.flagger_HiFi_and_ONT.bed.gz < <(grep -vE '^(#|chrom|track)' $A/22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/flagger_hifi_ont_intersect.hap$h.bed)
    for p in HiFi_1kb_QV20:HiFi ONT_10kb_QV15:ONT; do split $h < $f/${p%%:*}/final_flagger_prediction.bed | put $q/flagger/$n.flagger_${p##*:}.bed.gz; done
    for p in hifi:HiFi ont:ONT; do
      cpi $s/nucflag-misassembly-${p%%:*}.bed.gz $q/nucflag/$n.nucflag_${p##*:}.bed.gz
      cpi $s/gci-zero-depth-${p%%:*}.bed.gz $q/gci/$n.gci_zero_depth_${p##*:}.bed.gz; done
    for p in HiFi ONT; do zcat $A/34_NucFlag_ClassSummary/results/tables/nucflag_calls_annotated.tsv.gz | awk -v p=$p -v h=$h 'BEGIN{FS=OFS="\t"} $1==p&&$2==h&&$8=="structural"{print $4,$5,$6,$7}' | put $q/nucflag/$n.nucflag_structural_$p.bed.gz; done
    cpi $s/gci-zero-depth-both.bed.gz $q/gci/$n.gci_zero_depth_both.bed.gz
    cpi $s/craq-error-points.bed.gz $q/craq/$n.craq_errors.bed.gz
    cpi $s/craq-heterozygous-points.bed.gz $q/craq/$n.craq_heterozygous.bed.gz
    cpi $s/craq-low-coverage.bed.gz $q/craq/$n.craq_low_coverage.bed.gz
    cpi $s/craq-regional-aqi.bw $q/craq/$n.craq_regional_aqi.bw
    cpi $s/veritymap-kmer-discordance.bed.gz $q/veritymap/$n.veritymap_kmer_discordance.bed.gz
    # Merqury: 31-mers of the assembly absent from the hybrid read set (count > 1), merged, and QV in 10 kb windows (HiFi, k = 21)
    bedtools merge -i <(sort -k1,1 -k2,2n $A/28_QV_RawReads_k21_k31/work/qv/k31/final_merqury/hybrid_gt1/final.hap${h}_only.bed) | put $q/merqury/$n.unsupported_31mers.bed.gz
    awk 'BEGIN{FS=OFS="\t"} {x=$1; sub(/^::/,"",x); n=split(x,a,"[:-]"); print a[1],a[2],a[3],($4=="inf"?"inf":sprintf("%.2f",$4)),$2,$3}' \
      $R/Results/KOREF_Assembly/Assembly_Evaluation/Merqury_Evaluation/Merqury_QV_per_window/PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_R8.SV_SNV.hap$h.QV_per_window.k21.chunked.10000.qv | put $q/merqury/$n.qv_10kb_HiFi_k21.bed.gz
  done; }

hapmers(){ local e=$A/24_Hapmer_Regeneration/work/eval/NEW_k21_par3
  for h in 1 2; do n=$(H $h); b=$e/KOREF1_FinalASM.hapmerNEWpar3.k21.FinalASM.KOREF_S1.Trio_Specific.hap$h.Reordered
    zcat $b.sort.bed.gz | sed 's/\.hapmer$//' | put $O/quality_control/hapmers/$n.hapmers_k21.bed.gz
    grep -vE '^(#|track)' $b.100_20000.phased_block.bed | put $O/quality_control/hapmers/$n.phased_blocks.bed.gz; done; }

coverage(){ local c=$A/02_Flagger_Secphase_Evaluation/bam2cov
  g++ -O2 -o $T/cov2bins $D/11_Release_tracks/cov2bins.cpp
  for p in HiFi_1kb_QV20:HiFi ONT_10kb_QV15:ONT; do ( zcat $c/${p%%:*}/*.cov.gz | $T/cov2bins 100 $T/${p##*:} ) & done; wait
  mkdir -p $O/quality_control/read_depth
  for p in HiFi ONT; do for h in 1 2; do for m in all mapq10; do
    $PY $D/11_Release_tracks/bins2bw.py $T/$p.$m.tsv $h $O/assembly/$(H $h).fa.gz.fai $O/quality_control/read_depth/$(H $h).${p}_depth_$m.bw & done; done; done; wait; }

tables(){ mkdir -p $O/quality_control/tables; $PY - "$A/../supplementary_tables/scripts/_stage2_supplementary_numbering" $O/quality_control/tables $A/40_KnownIssues_Landscape/results/Supplementary_Table_9a.tsv <<'E'
import openpyxl, glob, sys
w = openpyxl.load_workbook(sorted(glob.glob(sys.argv[1] + "/*SupplementaryTables*.xlsx"))[-1], read_only=True, data_only=True)
ids = iter([l.split("\t")[0] for l in open(sys.argv[3])])      # entry IDs: in the BED files and here, not in the article
for k, n, t in (("Quality-control error-region catalogue", "error_region_catalogue", "Supplementary Table 4"), ("Known-issues track of", "known_issues_entries", "Supplementary Table 5a"), ("Flagger read-depth reliability", "flagger_by_sequence_class", "Table 8"), ("Per-haplotype per-chromosome", "per_chromosome_quality", "Table 6")):      # title of the sheet in the working file, file name, number in the article
    s = [x for x in w.sheetnames if k in str(next(w[x].iter_rows(max_row=1, values_only=True))[0])]; assert len(s) == 1, (k, s); s = s[0]
    with open(f"{sys.argv[2]}/{n}.tsv", "w") as o:
        for r in w[s].iter_rows(values_only=True):
            v = ["" if x is None else str(x).replace("\n", " ").replace(f"{s}.", f"{t}.") for x in r]
            while v and not v[-1]: v.pop()
            if n == "known_issues_entries" and len(v) > 1: v.insert(0, next(ids))
            if v: o.write(("# " if len(v) == 1 else "") + "\t".join(v) + "\n")
E
}

optical(){ local m=$O/optical_maps; mkdir -p $m   # only the format lines of the headers are kept (the rest names servers and operators)
  hd='^# (CMAP File Version|Label Channels|Number of Consensus)|^#[hf] '
  f(){ grep -aE "$hd" $1 | sed '/^# Label Channels/a # Nickase Recognition Site 1:\tGCTCTTC'; grep -av '^#' $1; }
  f $R/Resources/BioNano/Molecules_Assembled.cmap | gzip -n > $m/KOREF1_Bionano_Irys_NtBspQI.consensus_maps.cmap.gz
  f $A/26_OpticalMap_rDNA_Revalidation/work/molecules/molecules_dedup.cmap | pigz -n -p 16 > $m/KOREF1_Bionano_Irys_NtBspQI.molecules.cmap.gz
  pigz -n -p 16 -c $R/Resources/OpGen/OpGen_H_sapiens_proc_SpeI_250kb.maps > $m/KOREF1_OpGen_Argus_SpeI.molecules_min250kb.maps.gz; }


[ $# -eq 0 ] && set -- assembly annotation qc hapmers coverage tables optical
for s in "$@"; do echo "[$(date +%T)] $s"; $s; done; echo "[$(date +%T)] done"
