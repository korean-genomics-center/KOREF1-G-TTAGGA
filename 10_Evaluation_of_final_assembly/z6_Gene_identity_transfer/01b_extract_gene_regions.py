"""Extract the genomic gene-region DNA (introns included) for every ULC gene
from the KOREF1 hap1/hap2 assemblies, via a pure-python faidx reader.

Mapping the *genomic* region (not the spliced cDNA) with minimap2 asm20 gives a
clean colinear alignment to the syntenic locus in CHM13 / GRCh38 — the correct
basis for "is there an annotated gene at this locus?" annotation transfer.
(splice:hq on spliced cDNA under-mapped badly: 572 vs asm 962-991.)

Output: 00_query/ulc_gene_regions.fa  (header `>{hap}__{gene_id}`)
        00_query/ulc_gene_regions.index.tsv
"""
from __future__ import annotations
import csv
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import config as C  # noqa: E402

ASM = {
    'hap1': C.REPO / 'Results/KOREF_Assembly/Final_Assembly/'
                     'FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta',
    'hap2': C.REPO / 'Results/KOREF_Assembly/Final_Assembly/'
                     'FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta',
}
OUT_FA = C.STEP / '00_query/ulc_gene_regions.fa'
OUT_IDX = C.STEP / '00_query/ulc_gene_regions.index.tsv'


def load_fai(fa: Path):
    idx = {}
    with open(str(fa) + '.fai') as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split('\t')
            idx[name] = (int(length), int(offset), int(linebases), int(linewidth))
    return idx


def fetch(fh, fai, chrom, start, end):
    """1-based inclusive [start,end] -> uppercase sequence string."""
    length, offset, linebases, linewidth = fai[chrom]
    start = max(1, start)
    end = min(length, end)
    if end < start:
        return ''
    nl = linewidth - linebases  # newline bytes per line
    def byte_at(pos):  # pos 1-based
        return offset + (pos - 1) // linebases * linewidth + (pos - 1) % linebases
    b0 = byte_at(start)
    b1 = byte_at(end) + 1
    fh.seek(b0)
    raw = fh.read(b1 - b0)
    return raw.replace('\n', '').replace('\r', '').upper()


def main():
    rows = list(csv.DictReader(C.ULC_CATALOG.open(), delimiter='\t'))
    print(f'ULC catalog genes: {len(rows)}', flush=True)
    OUT_FA.parent.mkdir(parents=True, exist_ok=True)

    fais = {h: load_fai(ASM[h]) for h in ASM}
    handles = {h: open(ASM[h]) for h in ASM}

    n_written = 0
    n_skip = 0
    with OUT_FA.open('w') as out, OUT_IDX.open('w') as oidx:
        oidx.write('query_id\tgene_id\thap\tchrom\tstart\tend\tregion_len\n')
        for r in rows:
            hap = r['hap']; chrom = r['chrom']
            start = int(r['start']); end = int(r['end'])
            if chrom not in fais[hap]:
                n_skip += 1
                continue
            seq = fetch(handles[hap], fais[hap], chrom, start, end)
            if not seq:
                n_skip += 1
                continue
            qid = f"{hap}__{r['gene_id']}"
            out.write(f'>{qid}\n')
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + '\n')
            oidx.write(f"{qid}\t{r['gene_id']}\t{hap}\t{chrom}\t{start}\t{end}"
                       f"\t{len(seq)}\n")
            n_written += 1
    for h in handles.values():
        h.close()
    print(f'wrote {OUT_FA}  ({n_written} regions, {n_skip} skipped)', flush=True)
    print(f'wrote {OUT_IDX}', flush=True)


if __name__ == '__main__':
    main()
