#!/usr/bin/env python3
"""Personal-reference showcase: follow the SAME Iso-Seq FLNC reads on KOREF1 (diploid) and on CHM13.

For each locus, reads whose primary alignment on the KOREF1 diploid reference overlaps a
KOREF1 gene of interest are collected; their primary + supplementary alignments on CHM13
are then looked up by read name (whole-BAM scan; BAMs are small).

Inputs : rna_isoseq/p1-isoseq-allelic-koref-diploid-v1/align/{diploid,chm13}/*.bam
  (minimap2 2.31 -ax splice:hq -uf --secondary=no, same FLNC fastq for both references)
Outputs: work/isoseq_tracking.tsv (one row per read x reference alignment)
"""
import pysam, collections, sys, os

A = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/35_PersonalRef_Showcase"
I = ("/path/to/KOREF/20_Projects/P4_Haplotype_Multiomics/"
     "work/02_allelic_effects/rna_isoseq/p1-isoseq-allelic-koref-diploid-v1/align")
G = "/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/13_NovelGenes/06_phase2_gene_impact"
SAMPLES = ["blood_2018", "blood_2023", "cellline_2018"]
# KOREF1 windows (diploid BAM contig names use _h1/_h2)
LOCI = {
    "GSTM": [("chr1_h1", "chr1", 1, 109_830_000, 109_965_000), ("chr1_h2", "chr1", 2, 109_968_000, 110_078_000)],
    "APOBEC3": [("chr22_h1", "chr22", 1, 39_190_000, 39_350_000), ("chr22_h2", "chr22", 2, 37_428_000, 37_556_000)],
}
CHM13_WIN = {"GSTM": ("chr1", 109_680_000, 109_755_000), "APOBEC3": ("chr22", 39_425_000, 39_578_000)}


def genes(path, chrom, s, e):
    out = []
    for l in open(path):
        f = l.split("\t")
        if f[0] == chrom and int(f[2]) > s and int(f[1]) < e:
            out.append((int(f[1]), int(f[2]), f[4]))
    return out


def exons(path, chrom, s, e):
    d = collections.defaultdict(list)
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] == chrom and int(f[2]) > s and int(f[1]) < e:
            d[f[4]].append((int(f[1]), int(f[2])))  # key on symbol (gene IDs collide between haplotypes)
    return d


def blocks(r):
    return r.get_blocks()


def best_gene(r, gex, idmap):
    """gene whose exons overlap the read's aligned blocks the most (bp)."""
    bl = blocks(r)
    best, bp = "intergenic", 0
    for gid, ex in gex.items():
        o = 0
        for a, b in bl:
            for x, y in ex:
                o += max(0, min(b, y) - max(a, x))
        if o > bp:
            best, bp = idmap.get(gid, gid), o
    return best, bp


def main():
    idmap = {}
    rows = []
    for smp in SAMPLES:
        dip = pysam.AlignmentFile(f"{I}/diploid/{smp}.bam")
        chm = pysam.AlignmentFile(f"{I}/chm13/{smp}.bam")
        want = {}
        for locus, wins in LOCI.items():
            for ctg, chrom, hap, s, e in wins:
                gex = exons(f"{G}/koref1_hap{hap}.gene_canonical_exon.bed", chrom, s, e)
                for r in dip.fetch(ctg, s, e):
                    if r.is_secondary or r.is_supplementary or r.is_unmapped:
                        continue
                    g, bp = best_gene(r, gex, idmap)
                    want[r.query_name] = (locus, f"hap{hap}", g)
                    rows.append([smp, locus, r.query_name, "KOREF1", ctg, r.reference_start, r.reference_end,
                                 r.mapping_quality, r.get_tag("NM"), "P", g, bp,
                                 sum(l for op, l in r.cigartuples if op == 3), max([l for op, l in r.cigartuples if op == 3] or [0]),
                                 sum(l for op, l in r.cigartuples if op == 4), r.query_length])
        # CHM13 exon models for the two windows
        cgex = {k: exons(f"{G}/chm13_refseq.gene_canonical_exon.bed", *v) for k, v in CHM13_WIN.items()}
        found = collections.Counter()
        for r in chm.fetch(until_eof=True):
            if r.query_name not in want or r.is_secondary:
                continue
            locus, hp, g0 = want[r.query_name]
            found[r.query_name] += 1
            if r.is_unmapped:
                rows.append([smp, locus, r.query_name, "CHM13", "*", -1, -1, 0, -1, "U", "unmapped", 0, 0, 0, 0, r.query_length or 0])
                continue
            c, s, e = CHM13_WIN[locus]
            g, bp = ("outside_locus", 0)
            if r.reference_name == c and r.reference_end > s and r.reference_start < e:
                g, bp = best_gene(r, cgex[locus], {})
            rows.append([smp, locus, r.query_name, "CHM13", r.reference_name, r.reference_start, r.reference_end,
                         r.mapping_quality, r.get_tag("NM"), "S" if r.is_supplementary else "P", g, bp,
                         sum(l for op, l in r.cigartuples if op == 3), max([l for op, l in r.cigartuples if op == 3] or [0]),
                         sum(l for op, l in r.cigartuples if op in (4, 5)), r.infer_read_length()])
        for q in want:
            if found[q] == 0:
                rows.append([smp, want[q][0], q, "CHM13", "absent", -1, -1, 0, -1, "A", "absent", 0, 0, 0, 0, 0])
        print(smp, len(want), file=sys.stderr)
    hdr = ["sample", "locus", "read", "ref", "contig", "start", "end", "mapq", "NM", "type", "gene", "exon_bp",
           "intron_bp", "max_intron", "clip_bp", "read_len"]
    with open(f"{A}/work/isoseq_tracking.tsv", "w") as o:
        o.write("\t".join(hdr) + "\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
