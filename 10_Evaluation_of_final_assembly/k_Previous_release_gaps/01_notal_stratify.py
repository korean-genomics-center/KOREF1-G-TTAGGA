#!/usr/bin/env python3
"""
01_notal_stratify.py - 

Stratify the KOREF1-G-TTAGGA sequence that was NOT aligned by the previous
release KOREF-S1 v2.1 (SyRI 'NOTAL', reference = KOREF1-G-TTAGGA coordinates)
by chromosome and by a mutually exclusive region-type partition.

Inputs (read-only)
  SyRI per-chromosome outputs (KOREF1-G-TTAGGA hapN = reference, KOREF-S1 v2.1 = query):
    analyses/11_KOREF_S1_Comparison/perchr/hap{1,2}/syri/<chr>/koref1_vs_korefsv1_hap{1,2}_<chr>_syri.out
    (hap1 = paternal: chr1-22 + chrY; hap2 = maternal: chr1-22 + chrX; hap2 chr14/chr15 use the
     swap-corrected directories, *_nonrc directories are ignored, exactly as 15_*/scripts/03_*.py)
  Results/KOREF_Assembly annotations (FinalASM.KOREF_S1.Trio_Specific.hapN.Reordered.*):
    .fasta.fai, AlphaAnnotation .rm.cenSat.bed, BISER .SD...err_lt10.merged.bed

NOTAL definition / merge rule (reproduces 997 regions / 338.12 Mb used in the manuscript)
  rows with column 11 == 'NOTAL' and a reference coordinate (column 1 != '-');
  BED start = col2 - 1, end = col3; per haplotype sort + merge of overlapping or
  book-ended intervals (bedtools merge -d 0 semantics).
  997 = number of raw SyRI NOTAL records (536 hap1 + 461 hap2); the merged bp is 338.12 Mb.

Region classes (mutually exclusive, assigned in this priority order)
  1 rDNA            CenSat records whose name contains 'rDNA'
  2 CenSat          all other CenSat records (alpha HOR/dHOR/monomeric/mixed, HSat1A/1B/2/3,
                    beta/gamma satellites, other cenSat, and 'ct' centromeric transition)
  3 AcroPArm        chr13/14/15/21/22 from 0 to the start of the first active alpha-satellite HOR
                    record ('active_hor'), i.e. the short arm up to the centromere
  4 SD              BISER segmental duplications
  5 TeloSubtelo     terminal 500 kb of every chromosome end (sub-split: telomere = terminal 10 kb,
                    subtelomere = 10-500 kb)
  6 Other           everything else (unique / non-repetitive by these annotations)
"""
import os
import sys
from collections import defaultdict, OrderedDict

import pandas as pd

ROOT = "/path/to/KOREF"
A = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/25_KOREFS1_Gap_Stratification"
SYRI = f"{ROOT}/20_Projects/P1_TTAGGA_Resource/analyses/11_KOREF_S1_Comparison/perchr"
ASM = f"{ROOT}/Results/KOREF_Assembly"
TAB = f"{A}/results/tables"
BEDD = f"{A}/results/beds"
os.makedirs(TAB, exist_ok=True)
os.makedirs(BEDD, exist_ok=True)

HAPS = OrderedDict([
    ("hap1", dict(label="Paternal", chroms=[f"chr{i}" for i in range(1, 23)] + ["chrY"])),
    ("hap2", dict(label="Maternal", chroms=[f"chr{i}" for i in range(1, 23)] + ["chrX"])),
])
ACRO = ["chr13", "chr14", "chr15", "chr21", "chr22"]
TELO_BP = 10_000
SUBTELO_BP = 500_000
CLASSES = ["rDNA", "CenSat", "AcroPArm", "SD", "TeloSubtelo", "Other"]
CLASS_LABEL = {
    "rDNA": "rDNA",
    "CenSat": "Centromeric satellite (CenSat)",
    "AcroPArm": "Acrocentric short arm (non-satellite)",
    "SD": "Segmental duplication",
    "TeloSubtelo": "Telomere/subtelomere (terminal 500 kb)",
    "Other": "Other / unique",
}


def ann(hap):
    H = hap.capitalize()
    p = "FinalASM.KOREF_S1.Trio_Specific"
    return dict(
        fai=f"{ASM}/Final_Assembly/{p}.{hap}.Reordered.fasta.fai",
        censat=f"{ASM}/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/{H}/{p}.{hap}.Reordered.fasta.rm.cenSat.bed",
        sd=f"{ASM}/Repeat_Annotation/Segmental_Duplication/Biser/{H}/{p}.{hap}.Reordered.masked.SD.check_overlap.filt_overlap_50.err_lt10.merged.bed",
    )


# ---------------------------------------------------------------- interval helpers
# an interval set = dict chrom -> sorted, non-overlapping list of [s, e)

def merge(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def subtract(a, b):
    """a minus b (both merged, sorted)."""
    out, j = [], 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            bs, be = b[k]
            if bs > cur:
                out.append([cur, bs])
            cur = max(cur, be)
            if cur >= e:
                break
            k += 1
        if cur < e:
            out.append([cur, e])
    return out


def intersect(a, b):
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if s < e:
            out.append([s, e])
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def bp(ivs):
    return sum(e - s for s, e in ivs)


# ---------------------------------------------------------------- loaders

def read_fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path)}


def read_notal(hap, chroms):
    raw = defaultdict(list)
    rows = []
    for c in chroms:
        f = f"{SYRI}/{hap}/syri/{c}/koref1_vs_korefsv1_{hap}_{c}_syri.out"
        for line in open(f):
            p = line.rstrip("\n").split("\t")
            if len(p) < 11 or p[10] != "NOTAL" or p[0] == "-":
                continue
            s, e = int(p[1]) - 1, int(p[2])
            if s < 0:
                continue
            raw[p[0]].append([s, e])
            rows.append((p[0], s, e, p[8]))
    return raw, rows


def read_censat(path, ct_in_censat=True):
    rdna, cs, sub, active = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
    for line in open(path):
        if line.startswith("track"):
            continue
        p = line.rstrip("\n").split("\t")
        c, s, e, name = p[0], int(p[1]), int(p[2]), p[3]
        if "rDNA" in name:
            rdna[c].append([s, e])
            continue
        if ct_in_censat or not name.startswith("ct"):
            cs[c].append([s, e])
        if name.startswith("active_hor"):
            active[c].append(s)
            sc = "alpha_activeHOR"
        elif name.startswith(("hor", "dhor", "mon", "mixedAlpha")):
            sc = "alpha_other"
        elif name.startswith("HSat"):
            sc = name.split("(")[0]          # HSat1A / HSat1B / HSat2 / HSat3
        elif name.startswith("bSat"):
            sc = "bSat"
        elif name.startswith("gSat"):
            sc = "gSat"
        elif name.startswith("ct"):
            sc = "ct_transition"
        else:
            sc = "other_cenSat"
        sub[(c, sc)].append([s, e])
    return rdna, cs, sub, {c: min(v) for c, v in active.items()}


def read_bed3(path):
    d = defaultdict(list)
    for line in open(path):
        if line.startswith(("track", "#")):
            continue
        p = line.split()
        d[p[0]].append([int(p[1]), int(p[2])])
    return d


# ---------------------------------------------------------------- main
def run(ct_in_censat, suffix):
    """ct_in_censat=True is the main partition (as in manuscript Figure 3: satellite incl.
    transition regions); False is a sensitivity variant where CenSat 'ct' records fall
    through to the lower-priority classes."""
    summary_rows, class_rows, chr_rows, sub_rows, size_rows, telo_rows = [], [], [], [], [], []

    for hap, meta in HAPS.items():
        cfg = ann(hap)
        fai = read_fai(cfg["fai"])
        chroms = meta["chroms"]
        raw, rawrows = read_notal(hap, chroms)
        rdna, censat, censub, active_start = read_censat(cfg["censat"], ct_in_censat)
        sd = read_bed3(cfg["sd"])

        # raw + merged NOTAL BEDs
        with open(f"{BEDD}/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.raw.bed", "w") as fh:
            for c in chroms:
                for (cc, s, e, sid) in sorted(r for r in rawrows if r[0] == c):
                    fh.write(f"{cc}\t{s}\t{e}\t{sid}\t{e - s}\n")
        notal = {c: merge(raw.get(c, [])) for c in chroms}
        with open(f"{BEDD}/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.merged.bed", "w") as fh:
            for c in chroms:
                for s, e in notal[c]:
                    fh.write(f"{c}\t{s}\t{e}\t{e - s}\n")

        n_raw = len(rawrows)
        n_merged = sum(len(v) for v in notal.values())
        notal_bp = sum(bp(v) for v in notal.values())
        genome_bp = sum(fai[c] for c in chroms)
        summary_rows.append(dict(hap=hap, haplotype=meta["label"], n_syri_NOTAL_records=n_raw,
                                 n_merged_regions=n_merged, raw_sum_bp=sum(e - s for _, s, e, _ in rawrows),
                                 merged_bp=notal_bp, merged_Mb=round(notal_bp / 1e6, 3),
                                 genome_bp_compared=genome_bp,
                                 pct_of_haplotype=round(100 * notal_bp / genome_bp, 3)))

        # size distribution of merged regions
        bins = [(0, 1e3), (1e3, 1e4), (1e4, 1e5), (1e5, 1e6), (1e6, 1e7), (1e7, 1e12)]
        blab = ["<1 kb", "1-10 kb", "10-100 kb", "100 kb-1 Mb", "1-10 Mb", ">=10 Mb"]
        for (lo, hi), lab in zip(bins, blab):
            ls = [e - s for c in chroms for s, e in notal[c] if lo <= e - s < hi]
            size_rows.append(dict(hap=hap, size_bin=lab, n_regions=len(ls), bp=sum(ls),
                                  Mb=round(sum(ls) / 1e6, 3)))

        # class interval sets per chromosome (priority applied genome-wide)
        cls_by_chr = {}
        for c in chroms:
            L = fai[c]
            whole = [[0, L]]
            r_rdna = merge(rdna.get(c, []))
            r_cs = subtract(merge(censat.get(c, [])), r_rdna)
            used = merge(r_rdna + r_cs)
            acro = [[0, active_start[c]]] if c in ACRO and c in active_start else []
            r_acro = subtract(acro, used)
            used = merge(used + r_acro)
            r_sd = subtract(merge(sd.get(c, [])), used)
            used = merge(used + r_sd)
            telo = merge([[0, min(TELO_BP, L)], [max(0, L - TELO_BP), L]])
            subt = subtract(merge([[0, min(SUBTELO_BP, L)], [max(0, L - SUBTELO_BP), L]]), telo)
            r_telo = subtract(telo, used)
            r_subt = subtract(subt, used)
            r_ts = merge(r_telo + r_subt)
            used = merge(used + r_ts)
            r_other = subtract(whole, used)
            cls_by_chr[c] = dict(rDNA=r_rdna, CenSat=r_cs, AcroPArm=r_acro, SD=r_sd,
                                 TeloSubtelo=r_ts, Other=r_other, _telo=r_telo, _subt=r_subt)
            assert sum(bp(cls_by_chr[c][k]) for k in CLASSES) == L, (hap, c)

        # classify NOTAL pieces
        tot = defaultdict(int)
        gen = defaultdict(int)
        with open(f"{BEDD}/KOREF1_{hap}.NOTAL_vs_KOREFS1v2.1.classified{suffix}.bed", "w") as fh:
            pieces = []
            for c in chroms:
                row = dict(hap=hap, chrom=c)
                for k in CLASSES:
                    x = intersect(notal[c], cls_by_chr[c][k])
                    for s, e in x:
                        pieces.append((c, s, e, k))
                    row[k] = bp(x)
                    tot[k] += bp(x)
                    gen[k] += bp(cls_by_chr[c][k])
                row["total_bp"] = sum(row[k] for k in CLASSES)
                assert row["total_bp"] == bp(notal[c])
                row["n_syri_NOTAL_records"] = len(raw.get(c, []))
                row["n_merged_regions"] = len(notal[c])
                row["chrom_len_bp"] = fai[c]
                row["pct_of_chrom"] = round(100 * row["total_bp"] / fai[c], 3)
                chr_rows.append(row)
                telo_rows.append(dict(hap=hap, chrom=c,
                                      telomere_10kb_bp=bp(intersect(notal[c], cls_by_chr[c]["_telo"])),
                                      subtelomere_10_500kb_bp=bp(intersect(notal[c], cls_by_chr[c]["_subt"]))))
            order = {c: i for i, c in enumerate(chroms)}
            for c, s, e, k in sorted(pieces, key=lambda r: (order[r[0]], r[1])):
                fh.write(f"{c}\t{s}\t{e}\t{k}\t{e - s}\n")

        # dominant (largest-bp) class of each merged NOTAL region -> region counts per class
        dom = defaultdict(int)
        for c in chroms:
            pc = [p for p in pieces if p[0] == c]
            for rs, re_ in notal[c]:
                acc = defaultdict(int)
                for _, s, e, k in pc:
                    if s >= rs and e <= re_:
                        acc[k] += e - s
                dom[max(acc, key=acc.get)] += 1

        for k in CLASSES:
            class_rows.append(dict(hap=hap, haplotype=meta["label"], region_class=k,
                                   label=CLASS_LABEL[k], NOTAL_bp=tot[k], NOTAL_Mb=round(tot[k] / 1e6, 3),
                                   pct_of_NOTAL=round(100 * tot[k] / notal_bp, 2),
                                   n_regions_dominant_class=dom[k],
                                   class_genome_bp=gen[k], class_genome_Mb=round(gen[k] / 1e6, 3),
                                   pct_of_class_unaligned=round(100 * tot[k] / gen[k], 2) if gen[k] else 0))

        # CenSat sub-class breakdown (within the CenSat class, i.e. rDNA already removed)
        for (c, sc), ivs in censub.items():
            if c not in chroms:
                continue
            x = intersect(notal[c], subtract(merge(ivs), merge(rdna.get(c, []))))
            sub_rows.append(dict(hap=hap, chrom=c, censat_subclass=sc, NOTAL_bp=bp(x)))

    return summary_rows, class_rows, chr_rows, sub_rows, size_rows, telo_rows


# ---------------------------------------------------------------- write tables
for ct_flag, suffix in [(True, ""), (False, ".sensitivity_ctExcluded")]:
    print(f"===== partition{suffix or ' (main: CenSat incl. ct transition)'}")
    summary_rows, class_rows, chr_rows, sub_rows, size_rows, telo_rows = run(ct_flag, suffix)
    if not suffix:  # identical in both partitions
        pd.DataFrame(summary_rows).to_csv(f"{TAB}/notal_summary.tsv", sep="\t", index=False)
        pd.DataFrame(size_rows).to_csv(f"{TAB}/notal_region_size_distribution.tsv", sep="\t", index=False)
        pd.DataFrame(telo_rows).to_csv(f"{TAB}/notal_telomere_subtelomere_split.tsv", sep="\t", index=False)
    cdf = pd.DataFrame(class_rows)
    both = cdf.groupby("region_class", sort=False)[["NOTAL_bp", "class_genome_bp", "n_regions_dominant_class"]].sum().reset_index()
    both.insert(0, "hap", "diploid")
    both.insert(1, "haplotype", "Both")
    both.insert(3, "label", both.region_class.map(CLASS_LABEL))
    both["NOTAL_Mb"] = (both.NOTAL_bp / 1e6).round(3)
    both["pct_of_NOTAL"] = (100 * both.NOTAL_bp / both.NOTAL_bp.sum()).round(2)
    both["class_genome_Mb"] = (both.class_genome_bp / 1e6).round(3)
    both["pct_of_class_unaligned"] = (100 * both.NOTAL_bp / both.class_genome_bp).round(2)
    cdf = pd.concat([cdf, both[cdf.columns]], ignore_index=True)
    cdf.to_csv(f"{TAB}/notal_by_region_class{suffix}.tsv", sep="\t", index=False)

    chdf = pd.DataFrame(chr_rows)
    chdf.to_csv(f"{TAB}/notal_chr_by_class_bp{suffix}.tsv", sep="\t", index=False)
    mb = chdf.copy()
    for k in CLASSES + ["total_bp"]:
        mb[k] = (mb[k] / 1e6).round(3)
    mb = mb.rename(columns={"total_bp": "total_Mb"})
    mb.to_csv(f"{TAB}/notal_chr_by_class_Mb{suffix}.tsv", sep="\t", index=False)

    sdf = pd.DataFrame(sub_rows)
    sdf = sdf.groupby(["hap", "censat_subclass"])["NOTAL_bp"].sum().reset_index()
    sdf["NOTAL_Mb"] = (sdf.NOTAL_bp / 1e6).round(3)
    sdf.to_csv(f"{TAB}/notal_censat_subclass{suffix}.tsv", sep="\t", index=False)

    print(pd.DataFrame(summary_rows).to_string(index=False))
    print(cdf[["hap", "region_class", "NOTAL_Mb", "pct_of_NOTAL", "n_regions_dominant_class", "class_genome_Mb", "pct_of_class_unaligned"]].to_string(index=False))
    print(sdf.to_string(index=False))
    print(pd.DataFrame(size_rows).to_string(index=False))
