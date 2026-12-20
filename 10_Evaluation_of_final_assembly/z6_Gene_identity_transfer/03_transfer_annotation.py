"""Transfer reference-gene annotation onto ULC genes by mapped genomic locus.

Query  : 00_query/ulc_gene_regions.fa  (one genomic gene-region per ULC gene,
         introns included; header `{hap}__{gene_id}`).
Mapping: minimap2 -cx asm20 --secondary=no  -> region_vs_{chm13,grch38}.paf
         (asm20 beat asm5/splice on recall: 991 vs 962 vs 572 on CHM13).

Per ULC gene, for each reference:
  * gather all alignment blocks; choose the target chrom with the most matched
    bases; compute union query-coverage on that chrom and a match-weighted
    identity.  The gene "maps" if union qcov >= MIN_QCOV.
  * intersect every alignment block (on the chosen chrom) with reference gene
    intervals; the reference gene with the largest total overlap wins.

Annotation transfer (per gene):
  assigned = overlapping reference gene, preferring a protein-coding hit and
  preferring GRCh38/GENCODE (KOREF1 pipeline's primary source) when both refs
  give a protein-coding gene.

transfer_status:
  rediscovered_pcg          overlaps a protein-coding gene in >=1 reference
  rediscovered_noncoding    overlaps only lncRNA / pseudogene / other biotype
  unannotated_locus         maps to a reference genome but no gene at the locus
  koref1_specific_unmapped  region does not map to either reference (qcov<MIN)

special_group (reported separately):
  spurious | te_derived | sd_paralog_cluster | none
  derived from the 08 protein master-table (tier T5 / AntiFam / TE homology /
  large SwissProt paralog cluster).
"""
from __future__ import annotations
import bisect
import csv
import re
import sys
from collections import defaultdict, Counter
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

TE_RE = re.compile(
    r'LINE-1|L1 retro|LORF2|retrotranspos|transposable element|reverse transcriptase'
    r'|endonuclease.*reverse|Gag-Pol|pol polyprotein|Tigger|Mariner|Harbinger',
    re.IGNORECASE)
SD_CLUSTER_MIN = 10


# --------------------------------------------------------------------------- #
def load_region_index():
    """query_id -> (gene_id, hap, chrom, start, end, region_len)."""
    out = {}
    with C.QUERY_REGION_INDEX.open() as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            out[row['query_id']] = (row['gene_id'], row['hap'], row['chrom'],
                                    int(row['start']), int(row['end']),
                                    int(row['region_len']))
    return out


def load_rm(path: Path):
    """chrom -> sorted [(start,end,name,class,family)] from RepeatMasker BED."""
    by_chrom = defaultdict(list)
    if not path.exists():
        return {}
    with path.open() as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 8:
                continue
            by_chrom[f[0]].append((int(f[1]), int(f[2]), f[3], f[6], f[7]))
    out = {}
    for chrom, recs in by_chrom.items():
        recs.sort(key=lambda x: x[0])
        out[chrom] = ([x[0] for x in recs], recs)
    return out


def repeat_overlap(rm_index, chrom, s, e):
    """Return (te_fraction_of_region, dominant_class, dominant_family).
    s,e are 1-based inclusive KOREF1 coords."""
    if chrom not in rm_index:
        return 0.0, '.', '.'
    starts, recs = rm_index[chrom]
    hi = bisect.bisect_right(starts, e)
    i = hi - 1
    covered = 0
    best = None  # (ov, class, family)
    region = e - s + 1
    while i >= 0:
        rs, re_, name, cls, fam = recs[i]
        if re_ >= s:
            ov = min(e, re_) - max(s, rs) + 1
            if ov > 0:
                covered += ov
                if best is None or ov > best[0]:
                    best = (ov, cls, fam)
        if rs < s - 100_000:
            break
        i -= 1
    frac = min(1.0, covered / region) if region > 0 else 0.0
    if best is None:
        return 0.0, '.', '.'
    return round(frac, 3), best[1], best[2]


def load_ref_genes(path: Path):
    by_chrom = defaultdict(list)
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            by_chrom[row['chrom']].append((
                int(row['start']), int(row['end']),
                row['gene_name'], row['biotype'], row['ref_gene_id']))
    index = {}
    for chrom, recs in by_chrom.items():
        recs.sort(key=lambda x: x[0])
        index[chrom] = ([x[0] for x in recs], recs)
    return index


def genes_overlapping(index, chrom, blocks):
    """Sum overlap of each ref gene across all query alignment blocks on chrom.
    blocks = list of (s,e) 1-based inclusive. Return best (name,bio,gid,bp)."""
    if chrom not in index:
        return None
    starts, recs = index[chrom]
    tally = {}  # gene key -> [name,bio,gid,bp]
    for (s, e) in blocks:
        hi = bisect.bisect_right(starts, e)
        i = hi - 1
        while i >= 0:
            gs, ge, gn, bt, gid = recs[i]
            if ge >= s:
                ov = min(e, ge) - max(s, gs) + 1
                if ov > 0:
                    k = (gid, gn)
                    if k in tally:
                        tally[k][3] += ov
                    else:
                        tally[k] = [gn, bt, gid, ov]
            if gs < s - 5_000_000:
                break
            i -= 1
    if not tally:
        return None
    best = max(tally.values(), key=lambda x: x[3])
    return tuple(best)  # (name, bio, gid, bp)


def union_len(intervals):
    iv = sorted(intervals); tot = 0; cs = ce = None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1; cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def parse_region_paf(path: Path, ref_index):
    """query_id -> mapping dict (best target chrom by matched bp)."""
    recs = defaultdict(list)
    if path.exists():
        with path.open() as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) < 12:
                    continue
                recs[f[0]].append((
                    int(f[1]), int(f[2]), int(f[3]),  # qlen, qs, qe
                    f[5], int(f[7]) + 1, int(f[8]),    # tchrom, ts(1-based), te
                    int(f[9]), int(f[10])))            # nmatch, alnlen
    out = {}
    for q, v in recs.items():
        qlen = v[0][0]
        # choose target chrom with most matched bases
        by_chrom = defaultdict(int)
        for x in v:
            by_chrom[x[3]] += x[6]
        chrom = max(by_chrom, key=by_chrom.get)
        sub = [x for x in v if x[3] == chrom]
        qcov = union_len([(x[1], x[2]) for x in sub]) / qlen if qlen else 0.0
        nm = sum(x[6] for x in sub); al = sum(x[7] for x in sub)
        ident = nm / al if al else 0.0
        tspan = (min(x[4] for x in sub), max(x[5] for x in sub))
        blocks = [(x[4], x[5]) for x in sub]
        mapped = qcov >= C.MIN_QCOV
        rec = {'chrom': chrom, 'tspan': tspan, 'qcov': round(qcov, 4),
               'ident': round(ident, 4), 'mapped': mapped,
               'gene': '.', 'bio': '.', 'gid': '.', 'ov': 0}
        if mapped:
            ov = genes_overlapping(ref_index, chrom, blocks)
            if ov:
                rec['gene'], rec['bio'], rec['gid'], rec['ov'] = ov
        out[q] = rec
    return out


def load_master_gene_level():
    order = {'T1_known_protein': 1, 'T2_high_conf_novel': 2,
             'T3_domain_supported_novel': 3, 'T4_uncertain_novel': 4,
             'T5_spurious_likely': 5, 'T6_no_orf': 6}
    rows_by_gene = defaultdict(list)
    with C.MASTER_TABLE.open() as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            rows_by_gene[(row['gene_id'], row['hap'])].append(row)
    gene = {}
    sp_cluster = Counter()
    for key, rows in rows_by_gene.items():
        best = min(rows, key=lambda r: order.get(r['composite_tier_preview'], 9))
        gene[key] = {
            'best_tier': best['composite_tier_preview'],
            'homology_status': best.get('homology_status', ''),
            'antifam_hit': best.get('antifam_hit', ''),
            'sp_top_acc': best.get('sp_top_acc', ''),
            'sp_protein_name': best.get('sp_protein_name', ''),
            'ur_cluster_name': best.get('ur_cluster_name', ''),
            'nr_top_title': best.get('nr_top_title', ''),
            'top_pfam_name': best.get('top_pfam_name', ''),
        }
        acc = best.get('sp_top_acc', '')
        if acc:
            sp_cluster[acc] += 1
    return gene, sp_cluster


# --------------------------------------------------------------------------- #
def main():
    print('loading index + references...', flush=True)
    ridx = load_region_index()
    chm13_idx = load_ref_genes(C.REFGENE_CHM13)
    grch38_idx = load_ref_genes(C.REFGENE_GRCH38)

    print('parsing region PAFs + intersecting...', flush=True)
    mc = parse_region_paf(C.PAF_REGION_CHM13, chm13_idx)
    mg = parse_region_paf(C.PAF_REGION_GRCH38, grch38_idx)
    print(f'  CHM13 mapped {sum(v["mapped"] for v in mc.values())}/{len(mc)}'
          f' | GRCh38 mapped {sum(v["mapped"] for v in mg.values())}/{len(mg)}',
          flush=True)

    master, sp_cluster = load_master_gene_level()

    print('loading KOREF1 RepeatMasker...', flush=True)
    rm = {h: load_rm(C.KOREF1_RM[h]) for h in ('hap1', 'hap2')}

    empty = {'mapped': False, 'chrom': '.', 'tspan': (0, 0), 'qcov': 0,
             'ident': 0, 'gene': '.', 'bio': '.', 'gid': '.', 'ov': 0}
    rows = []
    for qid in sorted(ridx):
        gid, hap, chrom, start, end, rlen = ridx[qid]
        c = mc.get(qid, empty)
        g = mg.get(qid, empty)

        c_pcg = c['bio'] in C.PCG_BIOTYPES
        g_pcg = g['bio'] in C.PCG_BIOTYPES
        c_hit = c['gene'] != '.'
        g_hit = g['gene'] != '.'

        assigned_src = assigned_gene = assigned_bio = assigned_refid = '.'
        if g_pcg:
            assigned_src, assigned_gene, assigned_bio, assigned_refid = \
                'GRCh38', g['gene'], g['bio'], g['gid']
        elif c_pcg:
            assigned_src, assigned_gene, assigned_bio, assigned_refid = \
                'CHM13', c['gene'], c['bio'], c['gid']
        elif g_hit:
            assigned_src, assigned_gene, assigned_bio, assigned_refid = \
                'GRCh38', g['gene'], g['bio'], g['gid']
        elif c_hit:
            assigned_src, assigned_gene, assigned_bio, assigned_refid = \
                'CHM13', c['gene'], c['bio'], c['gid']

        if c_pcg or g_pcg:
            status = 'rediscovered_pcg'
        elif c_hit or g_hit:
            status = 'rediscovered_noncoding'
        elif c['mapped'] or g['mapped']:
            status = 'unannotated_locus'
        else:
            status = 'koref1_specific_unmapped'

        concordant = c_hit and g_hit and c['gene'] == g['gene'] and c['gene'] != '.'

        m = master.get((gid, hap), {})
        tier = m.get('best_tier', 'NA')
        antifam = str(m.get('antifam_hit', '')).lower() in ('true', '1')
        sp_acc = m.get('sp_top_acc', '')
        names = ' '.join([m.get('sp_protein_name', ''), m.get('ur_cluster_name', ''),
                          m.get('nr_top_title', ''), m.get('top_pfam_name', ''),
                          assigned_gene])
        te = bool(TE_RE.search(names)) or m.get('top_pfam_name', '') == \
            'Reverse transcriptase (RNA-dependent DNA polymerase)'
        sd_cluster = bool(sp_acc) and sp_cluster.get(sp_acc, 0) >= SD_CLUSTER_MIN
        rep_frac, rep_cls, rep_fam = repeat_overlap(
            rm.get(hap, {}), chrom, start, end)
        # repeat_te applies ONLY to genes with no reference gene at the locus
        # (the novel candidates). A gene that rediscovers a real annotated gene
        # is bona fide even if its introns are repeat-rich (~50% of human
        # introns are TEs), so it is NOT flagged as a repeat artefact.
        no_ref_gene = status in ('unannotated_locus', 'koref1_specific_unmapped')
        repeat_dom = rep_frac >= C.REPEAT_TE_FRAC and no_ref_gene
        if tier == 'T5_spurious_likely' or antifam:
            special = 'spurious'
        elif te:
            special = 'te_derived'
        elif repeat_dom:
            special = 'repeat_te'
        elif sd_cluster:
            special = 'sd_paralog_cluster'
        else:
            special = 'none'

        rows.append({
            'gene_id': gid, 'hap': hap, 'koref1_chrom': chrom,
            'koref1_start': start, 'koref1_end': end, 'region_len': rlen,
            'transfer_status': status,
            'assigned_source': assigned_src, 'assigned_gene_name': assigned_gene,
            'assigned_biotype': assigned_bio, 'assigned_ref_gene_id': assigned_refid,
            'concordant_refs': concordant,
            'chm13_mapped': c['mapped'], 'chm13_chrom': c['chrom'],
            'chm13_pos': f"{c['tspan'][0]}-{c['tspan'][1]}" if c['mapped'] else '.',
            'chm13_qcov': c['qcov'], 'chm13_ident': c['ident'],
            'chm13_gene': c['gene'], 'chm13_biotype': c['bio'],
            'chm13_overlap_bp': c['ov'],
            'grch38_mapped': g['mapped'], 'grch38_chrom': g['chrom'],
            'grch38_pos': f"{g['tspan'][0]}-{g['tspan'][1]}" if g['mapped'] else '.',
            'grch38_qcov': g['qcov'], 'grch38_ident': g['ident'],
            'grch38_gene': g['gene'], 'grch38_biotype': g['bio'],
            'grch38_overlap_bp': g['ov'],
            'master_tier': tier, 'homology_status': m.get('homology_status', ''),
            'repeat_overlap_frac': rep_frac, 'repeat_class': rep_cls,
            'repeat_family': rep_fam,
            'special_group': special,
        })

    C.FINAL_DIR.mkdir(parents=True, exist_ok=True)
    with C.TRANSFER_TABLE.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print(f'wrote {C.TRANSFER_TABLE} ({len(rows)} genes)', flush=True)
    write_summary(rows)


def write_summary(rows):
    n = len(rows)
    st = Counter(r['transfer_status'] for r in rows)
    sg = Counter(r['special_group'] for r in rows)
    src = Counter(r['assigned_source'] for r in rows)
    core = [r for r in rows if r['special_group'] == 'none']
    st_core = Counter(r['transfer_status'] for r in core)
    bio_core = Counter(r['assigned_biotype'] for r in core)

    L = []; P = L.append
    P('# ULC ortholog-annotation transfer — summary (genomic region, asm20)')
    P(f'total ULC genes: {n}')
    P('')
    P('## transfer_status (ALL genes)')
    for k, v in st.most_common():
        P(f'  {k:28s} {v:5d}  ({100*v/n:.1f}%)')
    P('')
    P('## special_group (separate lane: TE / SD-cluster / spurious)')
    for k, v in sg.most_common():
        P(f'  {k:22s} {v:5d}  ({100*v/n:.1f}%)')
    P('')
    P('## assigned_source')
    for k, v in src.most_common():
        P(f'  {k:10s} {v:5d}')
    P('')
    P(f'## CORE view (special_group==none; n={len(core)})')
    for k, v in st_core.most_common():
        P(f'  {k:28s} {v:5d}')
    P('  assigned_biotype within CORE:')
    for k, v in bio_core.most_common(12):
        P(f'    {k:34s} {v:5d}')
    P('')
    redis = st['rediscovered_pcg'] + st['rediscovered_noncoding']
    P('## headline')
    P(f'  annotation recovered (overlaps known ref gene): {redis} ({100*redis/n:.1f}%)')
    P(f'    - protein-coding   : {st["rediscovered_pcg"]}')
    P(f'    - noncoding/pseudo : {st["rediscovered_noncoding"]}')
    P(f'  unannotated locus (maps, no ref gene)         : {st["unannotated_locus"]}')
    P(f'  KOREF1-specific (unmapped to both refs)       : {st["koref1_specific_unmapped"]}')
    core_novel = st_core['unannotated_locus'] + st_core['koref1_specific_unmapped']
    P(f'  CORE true-novel candidates (excl TE/SD/spurious): {core_novel}')
    text = '\n'.join(L)
    C.SUMMARY.write_text(text + '\n')
    print('\n' + text, flush=True)
    print(f'\nwrote {C.SUMMARY}', flush=True)


if __name__ == '__main__':
    main()
