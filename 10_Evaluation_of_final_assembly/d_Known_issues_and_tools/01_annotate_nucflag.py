#!/usr/bin/env python3
"""Annotate every NucFlag v1.0.0a4 call (diploid minimap2 lr:hqae + SecPhase run)
with an exclusive sequence class and with its overlap to the known-issues track.

Inputs (read-only):
  NucFlag   analyses/06_.../summary/{HiFi,ONT}_minimap2_lrhqae_secphase.all_hap_chr46.nucflag.misassemblies.bed
            (the same files read by analyses/22 build_error_bins.py / build_known_issues.py)
  CenSat    Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{h}/*.rm.cenSat.bed
  SD        Results/KOREF_Assembly/Repeat_Annotation/Segmental_Duplication/Biser/Hap{h}/*.SD...merged.bed
  KI v3     analyses/29_ErrorContext_Recompute/results/tables/known_issues_v3.hap{h}.bed
            (157 concordant loci + 3 paternal low-confidence intervals KI_P_LC1-3)
  called    analyses/22_.../results/tables/known_issues/known_issues.hap{h}.called_bases.bed (13.52 Mb)

Class definitions follow analyses/22 build_fig2_tracks.annotation():
  rDNA   = cenSat rows whose name contains "rDNA"
  CenSat = cenSat rows whose name contains hor/mon/HSat/bSat/gSat/mixedAlpha (case-insensitive), minus rDNA
  SD     = Biser SD (merged), minus rDNA and CenSat
Exclusive priority used here: rDNA > low-confidence interval (LC) > CenSat > SD > Other.
LC is placed second so that every base inside the three disclosed low-confidence intervals is
reported as LC (LC1/LC3 abut, but do not contain, the chr13/chr15 rDNA arrays).
"ct" (centromere transition) and minor cenSat satellites (SST1, SATR, CER, ACRO1, COMP) are not
in CenSat (same as analyses/22); their overlap is reported separately as a sensitivity column.
"""
import bisect
import gzip
from collections import defaultdict
from pathlib import Path

BASE = Path("/path/to/KOREF")
P1 = BASE / "20_Projects/P1_TTAGGA_Resource"
OUT = P1 / "analyses/34_NucFlag_ClassSummary/results/tables"
NUC = {p: P1 / f"analyses/06_NucFlag_Minimap2Secphase_HapChr46_Evaluation/summary/{p}_minimap2_lrhqae_secphase.all_hap_chr46.nucflag.misassemblies.bed"
       for p in ("HiFi", "ONT")}
FAI = {h: BASE / f"Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta.fai" for h in (1, 2)}
CENSAT = {h: BASE / f"Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{h}/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.fasta.rm.cenSat.bed" for h in (1, 2)}
SD = {h: BASE / f"Results/KOREF_Assembly/Repeat_Annotation/Segmental_Duplication/Biser/Hap{h}/FinalASM.KOREF_S1.Trio_Specific.hap{h}.Reordered.masked.SD.check_overlap.filt_overlap_50.err_lt30.merged.bed" for h in (1, 2)}
KI3 = {h: P1 / f"analyses/29_ErrorContext_Recompute/results/tables/known_issues_v3.hap{h}.bed" for h in (1, 2)}
CALLED = {h: P1 / f"analyses/22_Flagger_SecPhase_KnownIssues/results/tables/known_issues/known_issues.hap{h}.called_bases.bed" for h in (1, 2)}

SAT_KEYS = ("hor", "mon", "hsat", "bsat", "gsat", "mixedalpha")
CLASSES = ["rDNA", "LowConf", "CenSat", "SD", "Other"]          # exclusive priority order
SEX_CHR_HAP = {"chrY": 1, "chrX": 2}
GROUP = {"collapse": "structural", "misjoin": "structural", "false_dup": "structural",
         "het_or_mismap": "het_or_mismap",
         "mismatch": "base_level", "insertion": "base_level", "deletion": "base_level",
         "low_quality": "base_level", "softclip": "base_level", "scaffold": "base_level",
         "homopolymer": "repeat_context", "dinucleotide": "repeat_context",
         "simple_repeat": "repeat_context", "other_repeat": "repeat_context"}


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def subtract(a, b):
    """a minus b; both merged sorted lists."""
    out, j = [], 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append((cur, b[k][0]))
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append((cur, e))
    return out


class IvIndex:
    """Merged intervals with fast overlap-bp queries."""
    def __init__(self, iv):
        self.iv = merge(iv)
        self.starts = [s for s, _ in self.iv]
        self.ends = [e for _, e in self.iv]

    def ov(self, s, e):
        i = bisect.bisect_right(self.ends, s)
        bp = 0
        while i < len(self.iv) and self.starts[i] < e:
            bp += min(e, self.ends[i]) - max(s, self.starts[i])
            i += 1
        return bp

    def total(self):
        return sum(e - s for s, e in self.iv)


def read_bed(path, name_col=None):
    rows = []
    for line in open(path):
        if line.startswith(("#", "track", "browser")):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 3:
            continue
        rows.append((p[0], int(p[1]), int(p[2]), p[name_col] if name_col is not None and len(p) > name_col else ""))
    return rows


def build_annotation(h):
    chr_len = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI[h])}
    cs = read_bed(CENSAT[h], 3)
    rd, sat, minor, ct, sd, lc, loci, called = (defaultdict(list) for _ in range(8))
    for c, s, e, n in cs:
        nl = n.lower()
        if "rdna" in nl:
            rd[c].append((s, e))
        elif any(k in nl for k in SAT_KEYS) or n.startswith("ct_"):
            sat[c].append((s, e))
        elif n == "ct":
            ct[c].append((s, e))
        else:
            minor[c].append((s, e))
    for c, s, e, _ in read_bed(SD[h]):
        sd[c].append((s, e))
    for c, s, e, n in read_bed(KI3[h], 3):
        (lc if n == "low_confidence_placement" else loci)[c].append((s, e))
    for c, s, e, _ in read_bed(CALLED[h]):
        called[c].append((s, e))
    ann = {}
    for c, L in chr_len.items():
        r = merge(rd[c])
        l_ = subtract(merge(lc[c]), r)
        s_ = subtract(subtract(merge(sat[c]), r), l_)
        d_ = subtract(subtract(subtract(merge(sd[c]), r), l_), s_)
        o_ = [(0, L)]
        for x in (r, l_, s_, d_):
            o_ = subtract(o_, x)
        ann[c] = {"len": L,
                  "cls": {"rDNA": IvIndex(r), "LowConf": IvIndex(l_), "CenSat": IvIndex(s_),
                          "SD": IvIndex(d_), "Other": IvIndex(o_)},
                  "lc_any": IvIndex(lc[c]), "minor_censat": IvIndex(minor[c]), "ct": IvIndex(ct[c]),
                  "loci157": IvIndex(loci[c]), "ki_v3": IvIndex(loci[c] + lc[c]),
                  "called": IvIndex(called[c])}
        tot = sum(ann[c]["cls"][k].total() for k in CLASSES)
        assert tot == L, (h, c, tot, L)
    return ann


def to_hap(chrom):
    if chrom.endswith("_Hap1"):
        return 1, chrom[:-5]
    if chrom.endswith("_Hap2"):
        return 2, chrom[:-5]
    if chrom in SEX_CHR_HAP:
        return SEX_CHR_HAP[chrom], chrom
    return None, None


def main():
    ann = {h: build_annotation(h) for h in (1, 2)}
    # assembly background
    with open(OUT / "assembly_class_bp.tsv", "w") as f:
        f.write("hap\tclass\tbp\tpct_of_hap\n")
        for h in (1, 2):
            tot = sum(a["len"] for a in ann[h].values())
            for k in CLASSES:
                bp = sum(a["cls"][k].total() for a in ann[h].values())
                f.write(f"{h}\t{k}\t{bp}\t{100*bp/tot:.4f}\n")
    cols = ["platform", "hap", "chrom_diploid", "chrom", "start", "end", "type", "type_group", "len",
            "score", "zscore", "af"] + [f"bp_{k}" for k in CLASSES] + \
           ["class", "bp_in_LC_any", "bp_minor_cenSat", "bp_ct", "bp_in_157_loci", "bp_in_KI_v3", "bp_in_called_bases",
            "in_known_issues_input"]
    n_skip = 0
    with gzip.open(OUT / "nucflag_calls_annotated.tsv.gz", "wt") as f:
        f.write("\t".join(cols) + "\n")
        for plat, path in NUC.items():
            for line in open(path):
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if p[3] == "correct":
                    continue
                h, c = to_hap(p[0])
                if h is None:
                    n_skip += 1
                    continue
                s, e = int(p[1]), int(p[2])
                if e <= s:
                    e = s + 1
                a = ann[h][c]
                bpc = {k: a["cls"][k].ov(s, e) for k in CLASSES}
                cls = max(CLASSES, key=lambda k: (bpc[k], -CLASSES.index(k)))
                grp = GROUP.get(p[3], "other")
                row = [plat, h, p[0], c, s, e, p[3], grp, e - s, p[4], p[9], p[10]] + [bpc[k] for k in CLASSES] + \
                      [cls, a["lc_any"].ov(s, e), a["minor_censat"].ov(s, e), a["ct"].ov(s, e),
                       a["loci157"].ov(s, e), a["ki_v3"].ov(s, e), a["called"].ov(s, e),
                       int(grp == "structural")]
                f.write("\t".join(map(str, row)) + "\n")
    print("skipped rows (unknown contig):", n_skip)


if __name__ == "__main__":
    main()
