"""Step 08 — resolve every ULC gene to a curated biotype (no unknown_likely_coding).

Integrates locus transfer (09) + special_group + protein evidence (08 master)
into a single curated_biotype (8-category vocabulary, putative families merged)
plus a human-readable curated_evidence string. Adds both columns to the
transfer table (in place).

Vocabulary (8):
  protein_coding              rediscovered a reference protein-coding gene
  lncRNA                      rediscovered a reference lncRNA
  pseudogene                  rediscovered a reference pseudogene (any subtype)
  other_ncRNA                 rediscovered other ncRNA (miRNA/TEC/...)
  TE_derived                  RepeatMasker>=50% or TE protein homology
  artifact_spurious_ORF       AntiFam / tier T5
  protein_coding_putative     ref-unannotated locus w/ homology OR domain OR
                              divergent PCG OR rediscovered uncertain-coding ref
  orphan_ORF_unvalidated      ref-unannotated locus, NO homology/domain (dark)
"""
from __future__ import annotations
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

ORDER = {'T1_known_protein': 1, 'T2_high_conf_novel': 2,
         'T3_domain_supported_novel': 3, 'T4_uncertain_novel': 4,
         'T5_spurious_likely': 5}


def load_master():
    M = defaultdict(list)
    with C.MASTER_TABLE.open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            M[(r['gene_id'], r['hap'])].append(r)
    return M


def normalize_nc(bt: str) -> str:
    if 'pseudogene' in bt:
        return 'pseudogene'
    if bt == 'lncRNA':
        return 'lncRNA'
    return 'other_ncRNA'


def curate(r, M):
    key = (r['gene_id'], r['hap'])
    rows = M.get(key, [])
    best = min(rows, key=lambda x: ORDER.get(x['composite_tier_preview'], 9)) if rows else None
    hom = best['homology_status'] if best else 'none'
    dom = any(x['domain_status'] == 'quality_domain'
              or (x['n_high_quality_domains'] or '0') != '0' for x in rows)
    name = ''
    if best:
        name = (best['sp_protein_name'] or best['ur_cluster_name']
                or best['nr_top_title'] or best['top_pfam_name'] or '')
        name = name.replace('sp|', '').split(' ', 1)
        name = name[1] if len(name) > 1 else (name[0] if name else '')
    sg = r['special_group']; ts = r['transfer_status']
    src = r['assigned_source']; gn = r['assigned_gene_name']; abi = r['assigned_biotype']

    if sg == 'spurious':
        return 'artifact_spurious_ORF', 'AntiFam/T5 spurious ORF'
    if sg in ('repeat_te', 'te_derived'):
        if sg == 'repeat_te':
            return 'TE_derived', f'RepeatMasker {r["repeat_class"]}/{r["repeat_family"]} >=50% of region'
        return 'TE_derived', f'TE protein homology ({name[:30]})'
    if ts == 'rediscovered_pcg':
        return 'protein_coding', f'rediscovered protein_coding {gn} ({src}) by locus'
    if ts == 'rediscovered_noncoding':
        if abi == 'unknown_likely_coding':
            return 'protein_coding_putative', f'rediscovered uncertain-coding locus {gn} ({src})'
        return normalize_nc(abi), f'rediscovered {abi} {gn} ({src}) by locus'
    # special none & not rediscovered: unannotated_locus / present_divergent / koref1_specific
    if ts == 'present_divergent' and abi in C.PCG_BIOTYPES:
        return 'protein_coding_putative', f'divergent paralog of {gn} ({src}, id 0.70-0.90)'
    if hom in ('strong_functional', 'strong'):
        return 'protein_coding_putative', f'strong homology to {name[:34]}; ref-unannotated locus'
    if dom:
        pf = best['top_pfam_name'] if best else ''
        return 'protein_coding_putative', f'domain-supported ({pf[:30]}); ref-unannotated locus'
    if hom in ('weak', 'nr_only'):
        return 'protein_coding_putative', f'weak homology to {name[:30]}; ref-unannotated locus'
    return 'orphan_ORF_unvalidated', 'orphan ORF: no homology/domain; needs RNA/structure validation'


def main():
    M = load_master()
    rows = list(csv.DictReader(C.TRANSFER_TABLE.open(), delimiter='\t'))
    cur = Counter(); byhap = defaultdict(Counter)
    for r in rows:
        cb, ev = curate(r, M)
        r['curated_biotype'] = cb
        r['curated_evidence'] = ev
        cur[cb] += 1; byhap[r['hap']][cb] += 1

    cols = list(rows[0].keys())
    with C.TRANSFER_TABLE.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print(f'rewrote {C.TRANSFER_TABLE} with curated_biotype/curated_evidence')

    print(f'\n=== curated_biotype (n={len(rows)}) ===')
    for k, v in cur.most_common():
        print(f'  {k:28s} {v:5d}  ({100*v/len(rows):.1f}%)  '
              f'hap1={byhap["hap1"][k]} hap2={byhap["hap2"][k]}')
    left = sum(1 for r in rows if r['curated_biotype'] == 'unknown_likely_coding')
    print(f'\n  unknown_likely_coding remaining: {left}')
    (C.FINAL_DIR / 'curated_biotype_summary.txt').write_text(
        '\n'.join(f'{k}\t{v}' for k, v in cur.most_common()) + '\n')


if __name__ == '__main__':
    main()
