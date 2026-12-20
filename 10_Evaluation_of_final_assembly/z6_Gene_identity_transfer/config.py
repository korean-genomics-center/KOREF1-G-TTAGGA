"""Shared paths for ULC ortholog-annotation transfer (step 09).

Goal: map the 1,576 ULC spliced cDNA transcripts (1,552 genes) onto CHM13 v2.0
and GRCh38 (GENCODE v49) genomes, then transfer the annotation of whichever
reference gene sits at the mapped locus. This recovers the "annotation gap"
ULC genes (de-novo CAT augPB/augCGP predictions that actually co-localise with
an already-annotated orthologue) and isolates the genuinely unannotated /
KOREF1-specific candidates.

TE / SD-expansion / spurious proteins (master-table tier T5 + AntiFam + the
8q21 GOR/ElonginA and LINE-1 ORF2 clusters) are flagged into a SEPARATE group
 so they do not inflate the true-novel candidate set.
"""
from pathlib import Path

# ---- roots -----------------------------------------------------------------
REPO = Path('/path/to/KOREF')
NG = REPO / 'Results/KOREF_Genomics/NovelGenes'
STEP = NG / '09_ulc_ortholog_annotation'

# ---- query (ULC spliced cDNA, hap-prefixed) --------------------------------
QUERY_FA = NG / '08_ulc_protein_redesign/01_orf_prediction/transcripts_hap_prefixed.fa'
QUERY_INDEX = NG / '08_ulc_protein_redesign/01_orf_prediction/transcripts_hap_prefixed.index.tsv'

# evidence tiers / homology from the protein redesign master table
MASTER_TABLE = NG / '08_ulc_protein_redesign/08_master_table/master_table.tsv'

# ULC gene catalog (gene-level metadata)
ULC_CATALOG = NG / '02_ulc_catalog/uncertain_gene_catalog.tsv'

# ---- references ------------------------------------------------------------
CHM13_FA = REPO / 'Resources/ReferenceGenome/CHM13/chm13v2.0.fa'
CHM13_GFF = REPO / 'Resources/ReferenceGenome/CHM13/Gene_Annotation/chm13.draft_v2.0.gene_annotation.gff3'
GRCH38_FA = REPO / 'Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa'
GRCH38_GFF = REPO / 'Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.primary_assembly.annotation.gff3'

# ---- KOREF1 RepeatMasker (authoritative TE call, by locus) -----------------
KOREF1_RM = {
    'hap1': REPO / 'Results/KOREF_Assembly/Repeat_Annotation/RepeatMasker/Hap1/'
                   'FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta.rm.bed',
    'hap2': REPO / 'Results/KOREF_Assembly/Repeat_Annotation/RepeatMasker/Hap2/'
                   'FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta.rm.bed',
}
# a ULC gene whose region is >= this fraction RepeatMasker TE/repeat is moved to
# the separate lane (repeat_te) regardless of protein-name TE keywords.
REPEAT_TE_FRAC = 0.50

# ---- tools -----------------------------------------------------------------
MINIMAP2 = REPO / 'Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2'

# ---- outputs ---------------------------------------------------------------
PAF_DIR = STEP / '01_paf'
# legacy spliced-cDNA splice:hq PAFs (under-mapped; kept for provenance)
PAF_CHM13 = PAF_DIR / 'ulc_vs_chm13.paf'
PAF_GRCH38 = PAF_DIR / 'ulc_vs_grch38.paf'
# canonical: genomic gene-region asm20 PAFs (one query per gene)
QUERY_REGION_FA = STEP / '00_query/ulc_gene_regions.fa'
QUERY_REGION_INDEX = STEP / '00_query/ulc_gene_regions.index.tsv'
PAF_REGION_CHM13 = PAF_DIR / 'region_vs_chm13.paf'
PAF_REGION_GRCH38 = PAF_DIR / 'region_vs_grch38.paf'
REFGENE_DIR = STEP / '02_reference_genes'
REFGENE_CHM13 = REFGENE_DIR / 'chm13_genes.tsv'
REFGENE_GRCH38 = REFGENE_DIR / 'grch38_genes.tsv'
FINAL_DIR = STEP / '03_final'
TRANSFER_TABLE = FINAL_DIR / 'ulc_ortholog_annotation.tsv'
SUMMARY = FINAL_DIR / 'summary.txt'
LOG_DIR = STEP / 'logs'

# ---- sensitive short-seq recheck (step 06) ---------------------------------
# asm20 (k19/w10) cannot place short (<~150 bp) regions, over-calling them
# "KOREF1-specific". Re-map the novel-candidate buckets with small k/w to tell
# genuine absence from a length artefact.
SENS_MM2_OPTS = ['-k11', '-w5', '-m20', '-A2', '-B4', '-O4,24', '-E2,1',
                 '--secondary=no']
PAF_SENS_CHM13 = STEP / '01_paf/sens_candidates_vs_chm13.paf'
PAF_SENS_GRCH38 = STEP / '01_paf/sens_candidates_vs_grch38.paf'
SENS_QUERY_FA = STEP / '00_query/candidate_regions.fa'
SENS_PRESENT_ID = 0.90      # cov>=MIN_QCOV & id>=this -> PRESENT
SENS_DIVERGENT_ID = 0.70    # cov>=MIN_QCOV & this<=id<PRESENT -> present_divergent

# ---- alignment confidence thresholds ---------------------------------------
# a transcript "maps" to a reference if its primary alignment covers >=50% of
# the query at >=90% identity (human-vs-human coding cDNA -> high identity)
MIN_QCOV = 0.50
MIN_IDENT = 0.90
# protein-coding biotypes (treated as PCG for transfer / biotype recommendation)
PCG_BIOTYPES = {
    'protein_coding', 'IG_C_gene', 'IG_D_gene', 'IG_J_gene', 'IG_V_gene',
    'TR_C_gene', 'TR_D_gene', 'TR_J_gene', 'TR_V_gene',
}
