"""QC / verification for the ULC ortholog-annotation transfer (step 09).

Emits a reproducible report:
  * transfer_status x master_tier crosstab
  * homology_status within rediscovered_pcg (locus rescues homology)
  * probe of canonical NoPARY annotation-gap symbols (PLCXD1, SHOX, ...)
  * koref1_specific / unannotated_locus composition

Writes 03_final/qc_report.txt.
"""
from __future__ import annotations
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

PROBE = {'PLCXD1', 'SHOX', 'P2RY8', 'PPP2R3B', 'ASMTL', 'SLC25A6', 'ZBED1',
         'CD99', 'CRLF2', 'AKAP17A', 'DHRSX', 'GTPBP6'}


def main():
    rows = list(csv.DictReader(C.TRANSFER_TABLE.open(), delimiter='\t'))
    L = []; P = L.append
    P(f'# QC — ULC ortholog-annotation transfer  (n={len(rows)})')

    tiers = ['T1_known_protein', 'T2_high_conf_novel', 'T3_domain_supported_novel',
             'T4_uncertain_novel', 'T5_spurious_likely', 'NA']
    ct = defaultdict(Counter)
    for r in rows:
        ct[r['transfer_status']][r['master_tier']] += 1
    P('\n## transfer_status x master_tier')
    P(f"{'status':28s}" + ''.join(f"{t.split('_')[0]:>7}" for t in tiers))
    for s in ['rediscovered_pcg', 'rediscovered_noncoding', 'unannotated_locus',
              'koref1_specific_unmapped']:
        P(f"{s:28s}" + ''.join(f"{ct[s][t]:>7}" for t in tiers))

    P('\n## homology_status within rediscovered_pcg '
      '(locus rescues protein-homology misses)')
    hs = Counter(r['homology_status'] for r in rows
                 if r['transfer_status'] == 'rediscovered_pcg')
    for k, v in hs.most_common():
        P(f'  {k:18s} {v}')

    P('\n## probe — canonical NoPARY annotation-gap symbols')
    got = defaultdict(list)
    for r in rows:
        if r['assigned_gene_name'] in PROBE:
            got[r['assigned_gene_name']].append(
                f"{r['hap']}/{r['assigned_source']}/{r['transfer_status']}")
    for g in sorted(PROBE):
        P(f'  {g:10s} {got.get(g, "-")}')

    for st in ['koref1_specific_unmapped', 'unannotated_locus']:
        sub = [r for r in rows if r['transfer_status'] == st]
        P(f'\n## {st}: n={len(sub)}')
        P(f"  special_group: {dict(Counter(r['special_group'] for r in sub))}")
        P(f"  chrom(top8): {dict(Counter(r['koref1_chrom'] for r in sub).most_common(8))}")
        lens = sorted(int(r['region_len']) for r in sub)
        P(f"  region_len median: {lens[len(lens)//2]}")

    # concordance of refs where both have a hit
    both = [r for r in rows if r['chm13_gene'] != '.' and r['grch38_gene'] != '.']
    conc = sum(1 for r in both if r['concordant_refs'] == 'True')
    P(f'\n## ref concordance (both refs have a gene): {conc}/{len(both)} '
      f'({100*conc/len(both):.1f}%) share the same gene_name')

    text = '\n'.join(L)
    (C.FINAL_DIR / 'qc_report.txt').write_text(text + '\n')
    print(text)
    print(f"\nwrote {C.FINAL_DIR / 'qc_report.txt'}")


if __name__ == '__main__':
    main()
