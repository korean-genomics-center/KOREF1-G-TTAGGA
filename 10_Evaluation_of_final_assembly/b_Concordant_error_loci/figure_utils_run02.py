"""
figure_utils_run02.py — COPY of KOREF_TTAGGA/Manuscript/figure_utils.py (2026-11-30)
with Flagger paths switchable via env FLAGGER_RUN (orig|run02). Nothing else changed.

figure_utils.py — shared constants, paths, colours, and data loaders
for KOREF manuscript figures.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.legend_handler import HandlerBase

sys.path.append("/path/to/KOREF/Workspace/KOREF_Assembly/Resources/Scripts")
from fasta_parser import read_fasta_as_dict

# ============================================================
# NATURE JOURNAL STYLE
# ============================================================
plt.rcParams.update({
    "font.family":          "sans-serif",
    "font.sans-serif":      ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size":            7,
    "axes.titlesize":       7,
    "axes.labelsize":       7,
    "xtick.labelsize":      6,
    "ytick.labelsize":      6,
    "legend.fontsize":      6,
    "legend.title_fontsize":6,
    "axes.linewidth":       0.6,
    "xtick.major.width":    0.5,
    "ytick.major.width":    0.5,
    "xtick.major.size":     2.5,
    "ytick.major.size":     2.5,
    "xtick.minor.width":    0.4,
    "ytick.minor.width":    0.4,
    "lines.linewidth":      1.0,
    "patch.linewidth":      0.5,
    "axes.spines.top":      False,
    "axes.spines.right":    False,
    "pdf.fonttype":         42,
    "svg.fonttype":         "none",
})

# Nature figure dimensions (inches)
FIG_W_SINGLE = 89  / 25.4   # 89 mm
FIG_W_DOUBLE = 183 / 25.4   # 183 mm
FIG_H_MAX    = 247 / 25.4   # 247 mm

# Typography scale
FS_PANEL  = 8    # panel label (a, b, c …)
FS_TITLE  = 7    # subplot title
FS_LABEL  = 7    # axis label
FS_TICK   = 6    # tick label
FS_ANNOT  = 5.5  # in-plot annotations
FS_LEGEND = 6    # legend text
FS_CHR    = 5.0  # chromosome labels

# ============================================================
# PATHS
# ============================================================
BASE = Path("/path/to/KOREF")

# Figure 1 — assembly stats
DICT_PATH_FASTA = {
    "KOREF1 (Pat)": BASE / "Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta",
    "KOREF1 (Mat)": BASE / "Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta",
    "CHM13":        BASE / "Resources/ReferenceGenome/CHM13/chm13v2.0.fa",
    "HG002 (Pat)":  Path("/path/to/KOREF/Resources/ReferenceGenome/HG002/GCA_018852605.3_hg002v1.1.pat_genomic.fna"),
    "HG002 (Mat)":  Path("/path/to/KOREF/Resources/ReferenceGenome/HG002/GCA_018852615.3_hg002v1.1.mat_genomic.fna"),
    "CN1 (Pat)":    BASE / "Resources/ReferenceGenome/CN1/CN1_pat.v1.0.1.fasta",
    "CN1 (Mat)":    BASE / "Resources/ReferenceGenome/CN1/CN1_mat.v1.0.1.fasta",
    "T2T-YAO (Pat)":BASE / "Resources/ReferenceGenome/T2T_YAO/T2T_Yao_pat_v1.1.fasta",
    "T2T-YAO (Mat)":BASE / "Resources/ReferenceGenome/T2T_YAO/T2T_Yao_mat_v1.1.fasta",
    "I002C (Pat)":  BASE / "Resources/ReferenceGenome/I002C/I002C_Paternal_v0.7.fasta",
    "I002C (Mat)":  BASE / "Resources/ReferenceGenome/I002C/I002C_Maternal_v0.7.fasta",
}

DICT_QV = {
    "KOREF1 (Pat)": 81.19, "KOREF1 (Mat)": 79.03,
    "CHM13":        73.94,
    "HG002 (Pat)":  76.31, "HG002 (Mat)":  76.10,
    "CN1 (Pat)":    59.36, "CN1 (Mat)":    60.10,
    "T2T-YAO (Pat)":72.28, "T2T-YAO (Mat)":70.49,
    "I002C (Pat)":  83.08, "I002C (Mat)":  82.05,
}

# Figure 2 — ideogram haplotype paths (built once at import time)
_HAP_LABELS = {1: "Paternal", 2: "Maternal"}
HAP_PATHS = {
    hap: {
        "fai":     BASE / f"Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{hap}.Reordered.fasta.fai",
        "qv":      BASE / f"Results/KOREF_Assembly/Assembly_Evaluation/Merqury_Evaluation/Merqury_QV/PolishedASM.KOREF_S1.Trio_Specific.UpperCase.Polish_R8.SV_SNV.hap{hap}.k21.perseq.qv",
        "centr":   BASE / f"Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap{hap}/FinalASM.KOREF_S1.Trio_Specific.hap{hap}.Reordered.fasta.rm.active.centromeres.bed",
        "sd":      BASE / f"Results/KOREF_Assembly/Repeat_Annotation/Segmental_Duplication/Biser/Hap{hap}/FinalASM.KOREF_S1.Trio_Specific.hap{hap}.Reordered.masked.SD.check_overlap.filt_overlap_50.err_lt30.merged.bed",
        "tel":     Path(f"/path/to/KOREF/Analysis/Telomere_FinalAssembly/results/tidk/FinalASM_hap{hap}_{_HAP_LABELS[hap]}_telomeric_repeat_windows.tsv"),
    }
    for hap in (1, 2)
}

def hap_path(hap, suffix):
    return HAP_PATHS[hap][suffix]

# Figure 3 — Flagger summary
# [22_Flagger_SecPhase_KnownIssues] Flagger run selected by env FLAGGER_RUN:
#   run02 (default) = analyses/02_Flagger_Secphase_Evaluation (Winnowmap2 + SecPhase v0.4.4)
#   orig            = Results/KOREF_Assembly/.../Flagger (Winnowmap2, no SecPhase; as submitted)
import os as _os
FLAGGER_RUN = _os.environ.get("FLAGGER_RUN", "run02")
FLAGGER_DIRS = {
    "orig":  BASE / "Results/KOREF_Assembly/Assembly_Evaluation/Flagger_Evaluation/Flagger",
    "run02": BASE / "20_Projects/P1_TTAGGA_Resource/analyses/02_Flagger_Secphase_Evaluation/flagger",
}
FLAGGER_DIR = FLAGGER_DIRS[FLAGGER_RUN]
PATH_FLAGGER_HIFI = FLAGGER_DIR / "HiFi_1kb_QV20/prediction_summary_final.tsv"
PATH_FLAGGER_ONT  = FLAGGER_DIR / "ONT_10kb_QV15/prediction_summary_final.tsv"

# Figure 3 — GCI (HiFi+ONT combined)
_GCI_SUFFIX = {1: "triobin_p0a", 2: "triobin_m0a"}
_GCI_BASE   = Path("/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result")
PATH_GCI = {
    hap: _GCI_BASE / f"Hap{hap}" / f"GCI_Result.hap{hap}.HiFi_ONT.Winnowmap2_Minimap2.{_GCI_SUFFIX[hap]}.gci"
    for hap in (1, 2)
}
PATH_GCI_ZERO = {
    hap: _GCI_BASE / f"Hap{hap}" / f"GCI_Result.hap{hap}.HiFi_ONT.Winnowmap2_Minimap2.{_GCI_SUFFIX[hap]}_two_type.0.depth.bed"
    for hap in (1, 2)
}

# Figure 3 — CRAQ (HiFi+ONT+SR combined)
_CRAQ_BASE = Path("/path/to/KOREF/Results/KOREF_Assembly/Assembly_Evaluation/CRAQ_Evaluation/CRAQ_Result/LongRead_Merged_All.ShortRead")
PATH_CRAQ_AQI = {
    hap: _CRAQ_BASE / f"Hap{hap}/runAQI_out/out_regional.AQI.bdg"
    for hap in (1, 2)
}

FLAGGER_CATS   = ["AUTOSOME_Non_CNTR_and_Non_SD", "CNTR_or_SD", "SD", "AUTOSOME", "SEX", "WHOLE_GENOME"]
FLAGGER_LABELS = ["Autosome\n(w/o CNTR/SD)", "CNTR or SD", "SD", "Autosome", "Sex Chr", "Whole\nGenome"]

# Alias — GCI and CRAQ use the same 6 categories as Flagger
GCI_CRAQ_CATS   = FLAGGER_CATS
GCI_CRAQ_LABELS = FLAGGER_LABELS

# Figure 2 upper panel — genomic region categories (display order)
REGION_CATS   = ["cntr", "sd", "rdna", "sex", "other_auto"]
REGION_LABELS = ["CNTR", "SD", "rDNA", "Sex\nChr", "Other\nAutosomal"]

# Figure 2 upper panel — additional annotation paths
_CENSAT_BASE = BASE / "Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation"
PATH_CENSAT = {
    hap: _CENSAT_BASE / f"Hap{hap}/FinalASM.KOREF_S1.Trio_Specific.hap{hap}.Reordered.fasta.rm.cenSat.bed"
    for hap in (1, 2)
}

_GFF3_BASE = BASE / "Results/KOREF_Assembly/Gene_Annotation/Final_Annotation"
PATH_GFF3 = {
    hap: _GFF3_BASE / f"KOREF1_ASM_Hap{hap}.CAT__CHM13_Liftoff__GRCh38_Liftoff.liftoff_final.gff3"
    for hap in (1, 2)
}

# HiFi has a single combined BED (both haps); ONT has per-hap BEDs
_FLAGGER_HIFI_BED = FLAGGER_DIR / "HiFi_1kb_QV20/final_flagger_prediction.bed"
if FLAGGER_RUN == "orig":
    _ONT_BED = {hap: FLAGGER_DIR / f"ONT_10kb_QV15/final_flagger_prediction.Hap{hap}.bed" for hap in (1, 2)}
else:  # run02 has only the combined BED; load_flagger_bed(hap=) splits it
    _ONT_BED = {hap: FLAGGER_DIR / "ONT_10kb_QV15/final_flagger_prediction.bed" for hap in (1, 2)}
PATH_FLAGGER_BED = {
    "HiFi": {hap: _FLAGGER_HIFI_BED for hap in (1, 2)},
    "ONT":  _ONT_BED,
}
for _h in (1, 2):
    HAP_PATHS[_h]["flagger"] = PATH_FLAGGER_BED["ONT"][_h]

# Chromosome order
CHR_ORDER = {f"chr{i}": i - 1 for i in range(1, 23)}
CHR_ORDER.update({"chrX": 22, "chrY": 23})

# ============================================================
# COLOURS
# ============================================================
COLOR_ASM     = {"KOREF1 (Pat)": "#CD313A", "KOREF1 (Mat)": "#0047A0"}
COLOR_HAP_BAR = {1: "#CD313A", 2: "#0047A0"}
COLOR_PLATFORM = {"HiFi": "#4A8F4A", "ONT": "#A8CFA8"}   # Flagger grouped bars

ANNOT_COLOR = {
    "centr": "#707070",
    "sd":    "#3DAAAA",
    "tel":   "#5DA87A",
}

FLAG_COLOR = {
    "Hap": "#B8D4B8",
    "Err": "#C07878",   # dusty rose   — matches upper-panel bar
    "Dup": "#C0A870",   # warm tan     — matches upper-panel bar
    "Col": "#9080B0",   # dusty purple — matches upper-panel bar
}

# ============================================================
# CUSTOM LEGEND HANDLERS
# ============================================================

class HandlerCentromere(HandlerBase):
    """Mini centromere constriction icon for legends."""
    def create_artists(self, legend, orig_handle,
                       xdescent, ydescent, width, height, fontsize, trans):
        cx = width / 2
        yt, yb   = height, 0.0
        tip_t    = height * 0.65
        tip_b    = height * 0.35
        fc       = orig_handle.get_facecolor()
        left  = mpatches.Polygon([[0, yb], [0, yt], [cx, height/2]],
                                  fc=fc, ec="none", transform=trans)
        right = mpatches.Polygon([[width, yb], [width, yt], [cx, height/2]],
                                  fc=fc, ec="none", transform=trans)
        top   = mpatches.Polygon([[cx - width*0.6, yt], [cx + width*0.6, yt], [cx, tip_t]],
                                  fc="white", ec="none", transform=trans)
        bot   = mpatches.Polygon([[cx - width*0.6, yb], [cx + width*0.6, yb], [cx, tip_b]],
                                  fc="white", ec="none", transform=trans)
        return [left, right, top, bot]

# ============================================================
# DATA LOADERS
# ============================================================

def fasta_lengths_from_fai(path_fai):
    d = {}
    with open(path_fai) as f:
        for line in f:
            v = line.split()
            d[v[0]] = int(v[1])
    return d

def get_total_length(d):
    return sum(len(seq) for seq in d.values())

def get_ng50(d):
    lens = sorted(len(seq) for seq in d.values())
    total, cumsum = sum(lens), 0
    for l in lens:
        cumsum += l
        if cumsum >= total / 2:
            return l

def load_qv_per_chr(path):
    df = pd.read_csv(path, sep=r"\s+",
                     names=["chr", "nerr", "tot", "qv", "errrate"])
    df.loc[np.isposinf(df["qv"]), "qv"] = 100.0
    df["_ord"] = df["chr"].map(CHR_ORDER)
    df = df.dropna(subset=["_ord"]).astype({"_ord": int})
    return df.sort_values("_ord").reset_index(drop=True)

def load_bed3(path):
    return pd.read_csv(path, sep="\t", header=None,
                       usecols=[0, 1, 2], names=["chr", "start", "end"])

def load_telomere_regions(path, dict_chr_to_len, min_count=50):
    df = pd.read_csv(path, sep="\t").rename(columns={"id": "chr"})
    df["total"] = df["forward_repeat_number"] + df["reverse_repeat_number"]
    records = []
    for chrname, grp in df.groupby("chr"):
        grp = grp.sort_values("window")
        chrlen = dict_chr_to_len.get(chrname, 0)
        if chrlen == 0:
            continue
        p_end = 0
        for _, r in grp.iterrows():
            if r["total"] >= min_count:
                p_end = int(r["window"])
            else:
                break
        if p_end > 0:
            records.append({"chr": chrname, "start": 0, "end": p_end})
        q_start = chrlen
        for _, r in grp.iloc[::-1].iterrows():
            if r["total"] >= min_count:
                q_start = max(0, int(r["window"]) - 1000)
            else:
                break
        if q_start < chrlen:
            records.append({"chr": chrname, "start": q_start, "end": chrlen})
    return pd.DataFrame(records, columns=["chr", "start", "end"])

_SEX_CHR_BY_HAP = {1: "chrY", 2: "chrX"}   # Hap1=Paternal(Y), Hap2=Maternal(X)

def load_flagger_bed(path, hap=None):
    """Load Flagger BED. If hap is given (1 or 2), filter to that haplotype.
    HiFi combined BED stores sex chromosomes without _Hap suffix."""
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chr", "start", "end", "label",
                            "score", "strand", "tstart", "tend", "rgb"])
    df = df[df["chr"].str.startswith("chr")]   # drop track header row
    if hap is not None:
        hap_sex  = _SEX_CHR_BY_HAP[hap]
        sex_mask = df["chr"] == hap_sex                      # HiFi: no _Hap suffix
        hap_mask = df["chr"].str.endswith(f"_Hap{hap}")
        df = df[sex_mask | hap_mask]
    df["chr"] = df["chr"].str.replace(r"_Hap\d+$", "", regex=True)
    return df

def load_flagger_summary(path):
    df = pd.read_csv(path, sep="\t", comment="#",
                     names=["Stat", "Metric_Type", "Entry_Type", "Category_Type",
                            "Category_Name", "Size_Bin", "Ref_Label",
                            "Err", "Dup", "Hap", "Col", "Unk"])
    return df[
        (df["Metric_Type"] == "base_level") &
        (df["Category_Type"] == "annotation") &
        (df["Entry_Type"] == "percentage")
    ].copy()

def load_rdna_bed(censat_path):
    """Load rDNA regions from cenSat.bed (rows with label == 'rDNA')."""
    df = pd.read_csv(censat_path, sep="\t", header=None,
                     usecols=[0, 1, 2, 3], names=["chr", "start", "end", "label"])
    return df[df["label"] == "rDNA"][["chr", "start", "end"]].reset_index(drop=True)


def load_immune_bed_from_gff3(gff3_path):
    """
    Extract immune locus BED from GFF3.
    Targets: HLA- genes (MHC, chr6), KIR genes (chr19),
             IGH/IGK/IGL genes (chr14/chr2/chr22).
    Nearby genes within 1 Mb are merged into a single locus interval.
    """
    import re
    name_pat = re.compile(r'gene_name=([^;]+)')
    records = []
    with open(gff3_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            m = name_pat.search(p[8])
            if not m:
                continue
            name = m.group(1)
            if (name.startswith("HLA-") or name.startswith("KIR") or
                    name.startswith("IGH") or name.startswith("IGK") or
                    name.startswith("IGL")):
                records.append({"chr": p[0], "start": int(p[3]) - 1, "end": int(p[4])})
    if not records:
        return pd.DataFrame(columns=["chr", "start", "end"])
    df = pd.DataFrame(records)
    merged = []
    for chr_, grp in df.groupby("chr"):
        ivs = sorted(zip(grp["start"], grp["end"]))
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce + 1_000_000:
                ce = max(ce, e)
            else:
                merged.append({"chr": chr_, "start": cs, "end": ce})
                cs, ce = s, e
        merged.append({"chr": chr_, "start": cs, "end": ce})
    return pd.DataFrame(merged)


def compute_error_by_region(flag_df, chr_len_dict, centr_df, sd_df, rdna_df):
    """
    Compute Err/Dup/Col bp per exclusive genomic category (REGION_CATS).
    Exclusivity priority (highest first): Sex Chr > rDNA > CNTR > SD > Other autosome.

    Returns:
      results_dict       — {err_label: {region_cat: bp_int}}
      region_totals_dict — {region_cat: total_bp_int}  (denominators for error-rate %)
    """
    auto_chrs = {c for c in chr_len_dict if c.startswith("chr") and c[3:].isdigit()}
    sex_chrs  = {c for c in chr_len_dict if c in ("chrX", "chrY")}

    def _a(df):
        return df[df["chr"].isin(auto_chrs)][["chr", "start", "end"]]

    rdna_a = _a(rdna_df)
    cntr_a = _a(centr_df)
    sd_a   = _a(sd_df)

    # Incremental unions → exclusive overlap via difference
    u1 = rdna_a
    u2 = pd.concat([rdna_a, cntr_a], ignore_index=True)
    u3 = pd.concat([rdna_a, cntr_a, sd_a], ignore_index=True)

    # Exclusive region total bp (denominators for error-rate %)
    auto_total = sum(chr_len_dict[c] for c in auto_chrs)
    region_totals = {
        "sex":        sum(chr_len_dict[c] for c in sex_chrs),
        "rdna":       _merged_bp(u1),
        "cntr":       max(0, _merged_bp(u2) - _merged_bp(u1)),
        "sd":         max(0, _merged_bp(u3) - _merged_bp(u2)),
        "other_auto": max(0, auto_total - _merged_bp(u3)),
    }

    results = {}
    for label in ("Err", "Dup", "Col"):
        err   = flag_df[flag_df["label"] == label][["chr", "start", "end"]]
        e_sex = err[err["chr"].isin(sex_chrs)]
        e_a   = err[err["chr"].isin(auto_chrs)]

        sex_bp  = _merged_bp(e_sex)
        ov1     = _overlap_bp(e_a, u1)
        ov2     = _overlap_bp(e_a, u2)
        ov3     = _overlap_bp(e_a, u3)
        total_a = _merged_bp(e_a)

        results[label] = {
            "sex":        sex_bp,
            "rdna":       ov1,
            "cntr":       ov2 - ov1,
            "sd":         ov3 - ov2,
            "other_auto": max(0, total_a - ov3),
        }
    return results, region_totals


def load_gci_zero_depth(path):
    """GCI zero-depth BED → chr, start, end."""
    return pd.read_csv(path, sep="\t", header=None, names=["chr", "start", "end"])

def load_craq_aqi_bdg(path):
    """CRAQ regional AQI BedGraph → chr, start, end, aqi."""
    return pd.read_csv(path, sep="\t", header=None, names=["chr", "start", "end", "aqi"])

# ── Interval helpers ──────────────────────────────────────────
def _merged_bp(df):
    """Total bp of merged (non-overlapping) intervals in a chr/start/end DataFrame."""
    if df is None or len(df) == 0:
        return 0
    total = 0
    for _, grp in df.groupby("chr"):
        ivs = sorted(zip(grp["start"], grp["end"]))
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                total += ce - cs
                cs, ce = s, e
        total += ce - cs
    return total

def _overlap_bp(query_df, subject_df):
    """Total bp of intersection between two BED DataFrames (vectorised per chr)."""
    if len(query_df) == 0 or len(subject_df) == 0:
        return 0
    total = 0
    subj_by_chr = {c: g for c, g in subject_df.groupby("chr")}
    for chr_name, qgrp in query_df.groupby("chr"):
        if chr_name not in subj_by_chr:
            continue
        sgrp = subj_by_chr[chr_name]
        qs = qgrp["start"].values[:, None]
        qe = qgrp["end"].values[:, None]
        ss = sgrp["start"].values[None, :]
        se = sgrp["end"].values[None, :]
        ov = np.maximum(0, np.minimum(qe, se) - np.maximum(qs, ss))
        total += int(ov.sum())
    return total

def _overlap_mask(windows_df, subject_df):
    """Boolean Series: True where windows_df row overlaps any row in subject_df."""
    result = pd.Series(False, index=windows_df.index)
    if len(subject_df) == 0:
        return result
    subj_by_chr = {c: g for c, g in subject_df.groupby("chr")}
    for chr_name, wgrp in windows_df.groupby("chr"):
        if chr_name not in subj_by_chr:
            continue
        sgrp = subj_by_chr[chr_name]
        ws = wgrp["start"].values[:, None]
        we = wgrp["end"].values[:, None]
        ss = sgrp["start"].values[None, :]
        se = sgrp["end"].values[None, :]
        result.loc[wgrp.index] = ((ws < se) & (we > ss)).any(axis=1)
    return result

# ── Category metric computation ───────────────────────────────
def compute_gci_category_covered(zero_depth_df, chr_len_dict, centr_df, sd_df):
    """
    Covered % per GCI_CRAQ_CATS category from zero-depth BED.
    sex_chrs are derived from chr_len_dict (chrX or chrY, whichever haplotype has).
    Returns dict GCI_CRAQ_CATS key → covered %.
    """
    auto_chrs = {c for c in chr_len_dict if c.startswith("chr") and c[3:].isdigit()}
    sex_chrs  = {c for c in chr_len_dict if c in ("chrX", "chrY")}

    auto_bp  = sum(chr_len_dict[c] for c in auto_chrs)
    sex_bp   = sum(chr_len_dict[c] for c in sex_chrs)
    total_bp = sum(chr_len_dict.values())

    centr_a = centr_df[centr_df["chr"].isin(auto_chrs)][["chr", "start", "end"]]
    sd_a    = sd_df[sd_df["chr"].isin(auto_chrs)][["chr", "start", "end"]]
    csd_a   = pd.concat([centr_a, sd_a], ignore_index=True)

    csd_bp  = _merged_bp(csd_a)
    sd_bp_  = _merged_bp(sd_a)
    ncsd_bp = auto_bp - csd_bp

    zd       = zero_depth_df[["chr", "start", "end"]]
    zd_auto  = zd[zd["chr"].isin(auto_chrs)]
    zd_sex   = zd[zd["chr"].isin(sex_chrs)]

    zd_auto_bp = _merged_bp(zd_auto)
    zd_sex_bp  = _merged_bp(zd_sex)
    zd_all_bp  = _merged_bp(zd)
    zd_csd_bp  = _overlap_bp(zd_auto, csd_a)
    zd_sd_bp   = _overlap_bp(zd_auto, sd_a)
    zd_ncsd_bp = zd_auto_bp - zd_csd_bp

    def _cov(uncov, tot):
        return 100.0 * (1.0 - uncov / tot) if tot > 0 else 100.0

    return {
        "AUTOSOME_Non_CNTR_and_Non_SD": _cov(zd_ncsd_bp,  ncsd_bp),
        "CNTR_or_SD":                   _cov(zd_csd_bp,   csd_bp),
        "SD":                           _cov(zd_sd_bp,    sd_bp_),
        "AUTOSOME":                     _cov(zd_auto_bp,  auto_bp),
        "SEX":                          _cov(zd_sex_bp,   sex_bp),
        "WHOLE_GENOME":                 _cov(zd_all_bp,   total_bp),
    }

def compute_craq_category_aqi(bdg_df, chr_len_dict, centr_df, sd_df):
    """
    Length-weighted mean AQI per GCI_CRAQ_CATS category from regional BedGraph.
    Returns dict GCI_CRAQ_CATS key → mean AQI %.
    """
    auto_chrs = {c for c in chr_len_dict if c.startswith("chr") and c[3:].isdigit()}
    sex_chrs  = {c for c in chr_len_dict if c in ("chrX", "chrY")}

    centr_a = centr_df[centr_df["chr"].isin(auto_chrs)][["chr", "start", "end"]]
    sd_a    = sd_df[sd_df["chr"].isin(auto_chrs)][["chr", "start", "end"]]
    csd_a   = pd.concat([centr_a, sd_a], ignore_index=True)

    bdg = bdg_df.copy()
    bdg["len"] = (bdg["end"] - bdg["start"]).astype(float)

    in_auto = bdg["chr"].isin(auto_chrs)
    in_sex  = bdg["chr"].isin(sex_chrs)
    in_csd  = _overlap_mask(bdg, csd_a)
    in_sd   = _overlap_mask(bdg, sd_a)

    def _wavg(mask):
        sub = bdg[mask]
        tot = sub["len"].sum()
        return float((sub["aqi"] * sub["len"]).sum() / tot) if tot > 0 else 100.0

    return {
        "AUTOSOME_Non_CNTR_and_Non_SD": _wavg(in_auto & ~in_csd),
        "CNTR_or_SD":                   _wavg(in_auto & in_csd),
        "SD":                           _wavg(in_auto & in_sd),
        "AUTOSOME":                     _wavg(in_auto),
        "SEX":                          _wavg(in_sex),
        "WHOLE_GENOME":                 _wavg(in_auto | in_sex),
    }

# ============================================================
# PANEL LABEL HELPER
# ============================================================
PANEL_LABEL_X = 0.02

def add_panel_label(fig, ax, label, use_ax_x=False):
    pos = ax.get_position()
    x = pos.x0 if use_ax_x else PANEL_LABEL_X
    fig.text(x, pos.y1, label,
             fontsize=FS_PANEL, fontweight="bold",
             va="bottom", ha="left",
             transform=fig.transFigure)

# ============================================================
# SAVE HELPER
# ============================================================

def save_figure(fig, out_dir, stem):
    """Save figure as PDF + TIFF (LZW) + PNG in out_dir with given stem."""
    base = Path(out_dir) / stem
    fig.savefig(str(base) + ".pdf",
                dpi=600, bbox_inches="tight", backend="pdf")
    fig.savefig(str(base) + ".tiff",
                dpi=600, bbox_inches="tight", format="tiff",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(str(base) + ".png",
                dpi=300, bbox_inches="tight")
    print(f"Saved → {base}.{{pdf,tiff,png}}")
