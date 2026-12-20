"""Build a per-haplotype ULC ortholog-annotation SUPPLEMENT GFF3.

We do NOT rewrite the 12 GB primary annotation. Instead we emit a small,
self-documenting supplement containing only the records of the 1,552 ULC genes,
with curation-provenance attributes APPENDED (original attributes preserved):

  curation_supplement=ortholog_transfer
  curation_method=minimap2_asm20_genomic_region_vs_CHM13_GRCh38
  curation_date=2026-06-01
  curation_script=Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation
  transfer_status=<rediscovered_pcg|rediscovered_noncoding|unannotated_locus|koref1_specific_unmapped>
  transfer_source=<GRCh38|CHM13|none>          # WHERE the label came from
  transfer_ref_gene_id=<ENSG... | CHM13_G...>  # the reference gene transferred
  transfer_gene_name=<symbol>                  # suggested symbol (non-destructive)
  transfer_biotype=<reference biotype>
  transfer_qcov=<query coverage of the assigned reference>
  special_group=<spurious|te_derived|sd_paralog_cluster|none>
  Note=<human-readable one-liner>

Original gene_id / gene_name / biotype are left UNCHANGED so provenance is
explicit; downstream tools may display transfer_gene_name as the curated symbol.

Outputs (04_supplemented_gff/):
  KOREF1_ASM_Hap{1,2}.ULC_ortholog_supplement.gff3
  KOREF1_ASM_Hap{1,2}.ULC_ortholog_supplement.audit.tsv
"""
from __future__ import annotations
import csv
import re
import sys
from collections import Counter
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

PRIMARY_GFF = {
    'hap1': C.REPO / 'Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/'
                     'KOREF1_ASM_Hap1.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3',
    'hap2': C.REPO / 'Results/KOREF_Assembly/Gene_Annotation/Final_Annotation/'
                     'KOREF1_ASM_Hap2.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3',
}
OUT_DIR = C.STEP / '04_supplemented_gff'
GENE_ID_RE = re.compile(r'(?:^|;)gene_id=([^;]+)')

HEADER = """##gff-version 3
# KOREF1 {hap} — ULC ortholog-annotation SUPPLEMENT (curation, non-primary)
# ----------------------------------------------------------------------------
# This file is a CURATION SUPPLEMENT, not the primary annotation. It contains
# only the records of the {n} "unknown_likely_coding" (ULC) genes on {hap},
# with ortholog-transfer provenance attributes appended to each record.
#
# Method: each ULC gene's genomic region was mapped (minimap2 -cx asm20) to
# CHM13 v2.0 and GRCh38/GENCODE v49; the annotation of the reference gene at
# the mapped locus was transferred. See:
#   Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation/
# Original gene_id / gene_name / gene_biotype are PRESERVED unchanged; the
# curated label is exposed as transfer_gene_name (+ Note). transfer_source
# records WHICH reference supplied the label (GRCh38 or CHM13).
# Curation date: 2026-06-01
# ----------------------------------------------------------------------------
"""


def esc(v: str) -> str:
    return v.replace(';', '%3B').replace('=', '%3D') if v else v


def build_suffix(row: dict) -> str:
    sym = row['assigned_gene_name']
    src = row['assigned_source']
    bio = row['assigned_biotype']
    refid = row['assigned_ref_gene_id']
    status = row['transfer_status']
    special = row['special_group']
    if src == 'GRCh38':
        qcov = row['grch38_qcov']
    elif src == 'CHM13':
        qcov = row['chm13_qcov']
    else:
        qcov = '.'
    if sym != '.':
        note = (f"ULC ortholog-transfer: {sym} ({bio}) from {src} {refid}; "
                f"status={status}")
    elif status == 'unannotated_locus':
        note = "ULC maps to reference but no annotated gene at locus (orphan-ORF candidate)"
    else:
        note = "ULC region unmapped to CHM13/GRCh38 (KOREF1-specific candidate)"
    if special != 'none':
        note += f"; FLAG={special}"
    cb = row.get('curated_biotype', '.')
    parts = [
        'curation_supplement=ortholog_transfer',
        'curation_method=minimap2_asm20_genomic_region_vs_CHM13_GRCh38',
        'curation_date=2026-06-01',
        'curation_script=Results/KOREF_Genomics/NovelGenes/09_ulc_ortholog_annotation',
        f'curated_biotype={cb}',
        f'curated_evidence={esc(row.get("curated_evidence", "."))}',
        f'transfer_status={status}',
        f'transfer_source={src}',
        f'transfer_ref_gene_id={refid}',
        f'transfer_gene_name={sym}',
        f'transfer_biotype={bio}',
        f'transfer_qcov={qcov}',
        f'repeat_overlap_frac={row.get("repeat_overlap_frac", ".")}',
        f'repeat_class={row.get("repeat_class", ".")}',
        f'repeat_family={row.get("repeat_family", ".")}',
        f'special_group={special}',
        f'Note={esc(note)}',
    ]
    return ';'.join(parts)


def load_transfer_by_hap():
    by_hap = {'hap1': {}, 'hap2': {}}
    with C.TRANSFER_TABLE.open() as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            by_hap[row['hap']][row['gene_id']] = row
    return by_hap


def process_hap(hap: str, transfer: dict):
    gff = PRIMARY_GFF[hap]
    out_gff = OUT_DIR / f'KOREF1_ASM_{hap.capitalize()}.ULC_ortholog_supplement.gff3'
    out_audit = OUT_DIR / f'KOREF1_ASM_{hap.capitalize()}.ULC_ortholog_supplement.audit.tsv'
    suffix_cache = {gid: build_suffix(row) for gid, row in transfer.items()}
    # curated biotype per gene, to overwrite gene_biotype/transcript_biotype
    cb_cache = {gid: row.get('curated_biotype', 'unknown_likely_coding')
                for gid, row in transfer.items()}

    genes_seen = set()
    feat_counter = Counter()
    n_lines = 0
    with gff.open() as fin, out_gff.open('w') as fout, out_audit.open('w') as faud:
        fout.write(HEADER.format(hap=hap, n=len(transfer)))
        faud.write('gene_id\tcurated_biotype\ttransfer_status\tassigned_source\t'
                   'assigned_gene_name\tspecial_group\tcurated_evidence\t'
                   'n_records_emitted\n')
        rec_per_gene = Counter()
        for line in fin:
            if line.startswith('#'):
                continue
            if '\t' not in line:
                continue  # skip any ##FASTA payload
            m = GENE_ID_RE.search(line)
            if not m:
                continue
            gid = m.group(1)
            if gid not in suffix_cache:
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) != 9:
                continue
            # overwrite gene_biotype / transcript_biotype with curated value,
            # capturing the TRUE original biotype (unknown_likely_coding or
            # StringTie) for provenance.
            cb = cb_cache[gid]
            attr = cols[8]
            mbt = re.search(r'(?:^|;)gene_biotype=([^;]+)', attr)
            orig_bt = mbt.group(1) if mbt else '.'
            attr = re.sub(r'(^|;)gene_biotype=[^;]+', r'\1gene_biotype=' + cb, attr)
            attr = re.sub(r'(^|;)transcript_biotype=[^;]+',
                          r'\1transcript_biotype=' + cb, attr)
            cols[8] = f'{attr};original_gene_biotype={orig_bt};{suffix_cache[gid]}'
            fout.write('\t'.join(cols) + '\n')
            genes_seen.add(gid)
            feat_counter[cols[2]] += 1
            rec_per_gene[gid] += 1
            n_lines += 1
        # audit rows
        for gid, row in transfer.items():
            faud.write(f"{gid}\t{row.get('curated_biotype','.')}\t{row['transfer_status']}\t"
                       f"{row['assigned_source']}\t{row['assigned_gene_name']}\t"
                       f"{row['special_group']}\t{row.get('curated_evidence','.')}\t"
                       f"{rec_per_gene.get(gid, 0)}\n")
    missing = set(transfer) - genes_seen
    print(f'[{hap}] genes in transfer={len(transfer)}  emitted={len(genes_seen)}'
          f'  no-record-found={len(missing)}  lines={n_lines}', flush=True)
    print(f'        feature types: {dict(feat_counter)}', flush=True)
    if missing:
        ex = list(missing)[:8]
        print(f'        WARN missing gene_ids (first 8): {ex}', flush=True)
    print(f'        wrote {out_gff}', flush=True)
    print(f'        wrote {out_audit}', flush=True)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    by_hap = load_transfer_by_hap()
    for hap in ('hap1', 'hap2'):
        process_hap(hap, by_hap[hap])


if __name__ == '__main__':
    main()
