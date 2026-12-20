#!/usr/bin/env python3
"""
Combine Flagger + GCI + CRAQ + NucFlag error calls into 100 kb bins per
chromosome (per haplotype), as a UNION error track for the Figure 16 ideogram.

Per bin: error_bp = bp covered by the union of all tools' error intervals;
error_frac = error_bp / bin_length. Also records which tools flag the bin.

Output: error_bins_100kb.tsv  (hap, chr, start, end, error_bp, error_frac,
        n_tools, tools)

All four tools are aligned to the same KOREF1 final assembly, so coordinates
are consistent per haplotype (chr names harmonised to chr1..chrY / chrX).
"""
# [22_Flagger_SecPhase_KnownIssues] COPY of manuscript/publication/Figures/Main/_data/build_error_bins.py (2026-11-30).
# Changes: figure_utils -> figure_utils_run02 (Flagger run via env FLAGGER_RUN), outputs to env ERRSET_DIR; NucFlag chrX/chrY fix via env NUCFLAG_SEXFIX (default 1).
import sys
from pathlib import Path
from collections import defaultdict

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figure_utils_run02 as fu

BASE = Path("/path/to/KOREF")
BIN = 100_000
import os
ERRSET_DIR = Path(os.environ.get("ERRSET_DIR", str(Path(__file__).resolve().parents[1] / "work" / "errset_run02_sexfix")))
ERRSET_DIR.mkdir(parents=True, exist_ok=True)
# chrX/chrY fix: in the 46-contig diploid FASTA the sex chromosomes are standalone
# contigs without a _Hap suffix. chrY belongs to hap1 (paternal), chrX to hap2
# (maternal). The original filter p[0].endswith("_Hap{n}") dropped them.
NUCFLAG_SEXFIX = os.environ.get("NUCFLAG_SEXFIX", "1") == "1"
SEX_CHR_BY_HAP = {1: "chrY", 2: "chrX"}
HOME = Path("/path/to/KOREF")

GCI = {1: BASE / "Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result/Hap1/GCI_Result.hap1.HiFi_ONT.Winnowmap2_Minimap2.triobin_p0a_two_type.0.depth.bed",
       2: BASE / "Results/KOREF_Assembly/Assembly_Evaluation/GCI_Evaluation/GCI_Result/Hap2/GCI_Result.hap2.HiFi_ONT.Winnowmap2_Minimap2.triobin_m0a_two_type.0.depth.bed"}
CRAQ_DIR = BASE / "Results/KOREF_Assembly/Assembly_Evaluation/CRAQ_Evaluation/CRAQ_Result/LongRead_Merged_All.ShortRead"
NUCFLAG_DIR = BASE / "20_Projects/P1_TTAGGA_Resource/analyses/06_NucFlag_Minimap2Secphase_HapChr46_Evaluation/summary"  # = Results/KOREF_Genomics/... link target
# Structural misassemblies only (exclude base-level/low-complexity noise like
# mismatch/low_quality/homopolymer that spread broadly and are not true errors).
NUCFLAG_BAD = {"misjoin", "collapse", "false_dup"}


def _bed3(path, keep=None, name_col=None):
    """Yield (chr, start, end) from a BED; optionally filter rows whose
    name_col value is in `keep`."""
    out = []
    for line in open(path):
        if line.startswith(("#", "track")):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 3 or not p[0].startswith("chr"):
            continue
        if keep is not None and name_col is not None:
            if len(p) <= name_col or p[name_col] not in keep:
                continue
        try:
            s, e = int(p[1]), int(p[2])
        except ValueError:
            continue
        if e < s:
            s, e = e, s
        if e == s:
            e = s + 1            # point error -> 1 bp
        out.append((p[0], s, e))
    return out


def flagger_intervals(hap):
    iv = []
    for plat in ("HiFi", "ONT"):
        df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[plat][hap], hap=hap)
        df = df[df["label"].isin(["Err", "Col"])]   # drop Dup (over-called)
        iv += list(zip(df["chr"], df["start"].astype(int), df["end"].astype(int)))
    return iv


def gci_intervals(hap):
    return _bed3(GCI[hap])


def craq_intervals(hap):
    iv = []
    iv += _bed3(CRAQ_DIR / f"Hap{hap}/runAQI_out/locER_out/out_final.CRE.bed")
    iv += _bed3(CRAQ_DIR / f"Hap{hap}/runAQI_out/strER_out/out_final.CSE.bed")
    return iv


def nucflag_intervals(hap):
    iv = []
    for plat in ("HiFi", "ONT"):
        f = NUCFLAG_DIR / f"{plat}_minimap2_lrhqae_secphase.all_hap_chr46.nucflag.misassemblies.bed"
        for line in open(f):
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            is_hap = p[0].endswith(f"_Hap{hap}")
            is_sex = NUCFLAG_SEXFIX and p[0] == SEX_CHR_BY_HAP[hap]
            if not (is_hap or is_sex):
                continue
            if p[3] not in NUCFLAG_BAD:
                continue
            c = p[0].replace(f"_Hap{hap}", "")
            s, e = int(p[1]), int(p[2])
            if e <= s:
                e = s + 1
            iv.append((c, s, e))
    return iv


def merge(intervals):
    by_chr = defaultdict(list)
    for c, s, e in intervals:
        by_chr[c].append((s, e))
    merged = {}
    for c, ivs in by_chr.items():
        ivs.sort()
        m = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        merged[c] = m
    return merged


def main():
    TOOLS = {"Flagger": flagger_intervals, "GCI": gci_intervals,
             "CRAQ": craq_intervals, "NucFlag": nucflag_intervals}
    out = ERRSET_DIR / "error_bins_100kb.tsv"
    rows = []
    for hap in (1, 2):
        chr_len = fu.fasta_lengths_from_fai(fu.hap_path(hap, "fai"))
        chr_len = {c: L for c, L in chr_len.items() if c.startswith("chr")}
        # per-tool merged intervals (for n_tools / tools flag)
        tool_merged = {t: merge(fn(hap)) for t, fn in TOOLS.items()}
        # union of all tools
        union_merged = merge([iv for t in TOOLS for iv in
                              [(c, s, e) for c, m in tool_merged[t].items() for s, e in m]])
        for c, L in chr_len.items():
            nbins = (L + BIN - 1) // BIN
            err_bp = defaultdict(float)
            for s, e in union_merged.get(c, []):
                b0, b1 = s // BIN, (e - 1) // BIN
                for b in range(b0, min(b1, nbins - 1) + 1):
                    bs, be = b * BIN, min((b + 1) * BIN, L)
                    ov = min(e, be) - max(s, bs)
                    if ov > 0:
                        err_bp[b] += ov
            # which tools flag each bin
            tool_bins = {}
            for t, mg in tool_merged.items():
                hit = set()
                for s, e in mg.get(c, []):
                    for b in range(s // BIN, min((e - 1) // BIN, nbins - 1) + 1):
                        hit.add(b)
                tool_bins[t] = hit
            for b in range(nbins):
                bs, be = b * BIN, min((b + 1) * BIN, L)
                blen = be - bs
                flagged = [t for t in TOOLS if b in tool_bins[t]]
                rows.append((hap, c, bs, be, int(err_bp.get(b, 0)),
                             err_bp.get(b, 0) / blen, len(flagged),
                             ",".join(flagged) if flagged else "."))
        print(f"hap{hap}: {len(chr_len)} chr, "
              f"{sum(1 for r in rows if r[0]==hap)} bins")
    with open(out, "w") as f:
        f.write("hap\tchr\tstart\tend\terror_bp\terror_frac\tn_tools\ttools\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.5f}\t{r[6]}\t{r[7]}\n")
    print(f"Wrote {out}  ({len(rows)} bins)")


if __name__ == "__main__":
    main()
