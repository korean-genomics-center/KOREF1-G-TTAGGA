#!/usr/bin/env python3
"""Compile the deliverable tables:
  results/tables/rdna_cn_summary.tsv   read-based vs assembled 45S copy number (one row per method)
  results/tables/rdna_per_array.tsv    per-array assembled units, depth ratios, marker/tiling/anchoring evidence,
                                       optical-map (analysis 26) comparison
usage: 18_compile_tables.py <analysis_dir> <optical_summary_tsv>
"""
import sys
import os
import re
import csv
import statistics as st

D, OPT = sys.argv[1:3]
T = f"{D}/results/tables"
W = f"{D}/work"
UNIT = 44838


def rt(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def idx(rows, key="array_id"):
    return {r[key]: r for r in rows}


# ---------------- copy-number summary ----------------
rows = []
km = rt(f"{T}/rdna_kmer_cn_summary.tsv")
asm_units = rt(f"{T}/assembled_units_per_array.tsv")
n_full = sum(int(r["n_full_units"]) for r in asm_units)
n_cod = sum(int(r["n_coding_units"]) for r in asm_units)
asm_bp = sum(int(r["array_len_bp"]) for r in asm_units)
rows.append(("assembly", "assembled arrays (KY962518 alignment)", "KOREF1 T2T diploid", f"{n_full}",
             f"full-length units (>=90% of unit); {n_cod} complete 18S-5.8S-28S coding units; "
             f"{asm_bp} bp in 11 arrays = {asm_bp/UNIT:.1f} unit-equivalents (hap1 41 / hap2 69 full units)"))
for r in km:
    if r["dataset"] == "assembly_hap1+hap2" and r["kmer_group"] == "45S_coding_18S_5.8S_28S":
        rows.append(("assembly", "k-mer pipeline applied to assembly (sanity check)", "assembly hap1+hap2",
                     r["CN_median_GCmatched"], "same rDNA-specific 31-mers and controls as the read-based rows"))


def kmrow(ds, grp, label, reads, note):
    for r in km:
        if r["dataset"] == ds and r["kmer_group"] == grp:
            rows.append(("read_kmer_depth_ratio", label, reads, r["CN_median_GCmatched"],
                         f"95% CI {r['CN_GCmatched_95CI']} (1 kb block x control bootstrap); IQR {r['CN_GCmatched_IQR']}; "
                         f"n_kmers={r['n_kmers']}; haploid k-mer depth={r['haploid_depth']}; {note}"))


kmrow("illumina", "whole_unit_GC40-60", "31-mer depth ratio, moderate-GC unit k-mers (40-60% GC)", "Illumina NovaSeq (2 runs)",
      "preferred Illumina estimate; GC>70% regions (most of 28S/ETS/ITS) are under-covered by Illumina")
kmrow("illumina", "18S", "31-mer depth ratio, 18S", "Illumina NovaSeq", "18S is moderately GC-rich (~56%)")
kmrow("illumina", "IGS", "31-mer depth ratio, IGS", "Illumina NovaSeq", "IGS k-mers include inter-copy variant sites")
kmrow("illumina", "45S_coding_18S_5.8S_28S", "31-mer depth ratio, 18S+5.8S+28S", "Illumina NovaSeq",
      "biased low by GC dropout in 28S (per-bin CN 0-200 at GC>75%); do not cite")
kmrow("hifi", "whole_unit", "31-mer depth ratio, whole unit", "PacBio HiFi L1000 QV20",
      "HiFi under-represents rDNA (see calibration row); lower bound")
kmrow("hifi", "45S_coding_18S_5.8S_28S", "31-mer depth ratio, 18S+5.8S+28S", "PacBio HiFi L1000 QV20",
      "HiFi under-represents rDNA; lower bound")


def unit_depth(p):
    d = [int(l.split()[2]) for l in open(p)]
    return d


for tech, base_key, label in (("ont", "ont_q0_baseline", "ONT R10.4.1 L10kb QV15 (all reads, recruited)"),
                              ("hifi", "hifi_q0_baseline", "PacBio HiFi L1000 QV20 (all reads, recruited)")):
    p = f"{W}/recruit/{tech}.unit_depth.tsv"
    if not os.path.exists(p):
        continue
    d = unit_depth(p)
    dep = rt(f"{T}/rdna_array_depth.tsv")
    base = float(dep[0][base_key])
    bins = [sum(d[i:i + 1000]) / 1000 / base for i in range(0, 44000, 1000)]
    bins.sort()
    rows.append(("read_alignment_depth_ratio", "mean depth on KY962518 unit / genome per-copy median depth", label,
                 f"{st.mean(d)/base:.0f}",
                 f"per-copy baseline {base:.1f}x (3,000 random 10 kb windows of the diploid BAM); 1 kb-bin range "
                 f"{bins[0]:.0f}-{bins[-1]:.0f} (2.5-97.5%: {bins[1]:.0f}-{bins[-2]:.0f}); "
                 + ("flat profile across the unit (no GC dropout)" if tech == "ont" else
                    "wave-shaped profile, rDNA under-represented in HiFi")))
# HiFi calibration by single-copy array-variant k-mers
mk = f"{W}/tiling/markers.tsv"
if os.path.exists(mk):
    v = [int(r["hifi_count"]) for r in rt(mk) if r["internal"] == "1" and 10 <= int(r["hifi_count"]) <= 45]
    from collections import Counter
    c = Counter(v)
    mode = max(range(15, 40), key=lambda x: sum(c[y] for y in range(x - 2, x + 3)))
    ctrl = [r for r in km if r["dataset"] == "hifi"][0]
    h = float(ctrl["haploid_depth"])
    whole = [r for r in km if r["dataset"] == "hifi" and r["kmer_group"] == "whole_unit"][0]
    corr = float(whole["CN_median_GCmatched"]) * h / mode
    rows.append(("read_kmer_depth_ratio_calibrated", "HiFi 31-mer CN rescaled by rDNA-local single-copy depth",
                 "PacBio HiFi", f"{corr:.0f}",
                 f"assembly-unique array-internal 31-mers peak at {mode}x vs genome-wide single-copy {h:.0f}x "
                 f"(factor {mode/h:.2f}); inferred correction, cite only as supporting"))
# ribotin
rp = f"{W}/ribotin/ref_hifi/consensus_path.gaf"
if os.path.exists(rp):
    cov, ln = {}, {}
    for l in open(f"{W}/ribotin/ref_hifi/graph.gfa"):
        if l[0] == "S":
            p = l.split("\t")
            cov[p[1]] = float(re.search(r"ll:f:([\d.]+)", l).group(1))
            ln[p[1]] = len(p[2])
    nodes = re.findall(r"[<>]([^<>]+)", open(rp).read().split("\t")[5])
    vv = sorted((cov[n], ln[n]) for n in nodes)
    tot = sum(l for _, l in vv)
    acc = 0
    for c_, l_ in vv:
        acc += l_
        if acc >= tot / 2:
            med = c_
            break
    clen = int(open(f"{W}/ribotin/ref_hifi/consensus.fa.fai").read().split()[1])
    h = float([r for r in km if r["dataset"] == "hifi"][0]["haploid_depth"])
    rows.append(("ribotin", "ribotin-ref 1.5 (HiFi only): heaviest-path k=101 coverage / HiFi per-copy k-mer depth",
                 "PacBio HiFi rDNA reads", f"{med/h:.0f}",
                 f"consensus {clen} bp; median node coverage on consensus path {med:.0f}; heavy path excludes minor "
                 f"alleles and inherits HiFi rDNA depletion -> lower bound; ribotin itself reports no CN in ref mode"))
mf = f"{W}/ribotin/ref_hifi_ont/morphs.fa"
if os.path.exists(mf):
    n = 0
    cov = []
    for l in open(mf):
        if l.startswith(">"):
            n += 1
            m = re.search(r"coverage[_=:]?(\d+)", l)
            if m:
                cov.append(int(m.group(1)))
    rows.append(("ribotin", "ribotin-ref 1.5 (HiFi + ONT >=100 kb): ONT morphs", "HiFi + ONT UL", f"{n}",
                 f"distinct morphs (unit-level haplotypes); summed ONT read support {sum(cov)}; morph count is not a "
                 f"copy number (one morph can occur many times; ONT reads sample units)"))
with open(f"{T}/rdna_cn_summary.tsv", "w") as f:
    f.write("category\tmethod\treads\tCN_estimate_diploid_45S\tCI_notes\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")

# ---------------- per-array table ----------------
A = idx(asm_units)
dep = idx(rt(f"{T}/rdna_array_depth.tsv"))
mk = idx(rt(f"{W}/tiling/marker_summary_per_array.tsv"))
th = idx(rt(f"{W}/tiling/hifi.tiling_summary.hapfilt.tsv"))
to = idx(rt(f"{W}/tiling/ont.tiling_summary.hapfilt.tsv"))
anc = {}
ap = f"{W}/ontanchor/ont_anchor_summary.tsv"
if os.path.exists(ap):
    for r in rt(ap):
        anc.setdefault(r["array_id"], {})[r["side"]] = r
opt = idx(rt(OPT))
cols = ["array_id", "parent", "array_len_bp", "assembled_full_units", "assembled_coding_units",
        "hifi_depth_ratio", "ont_depth_ratio", "ont_depth_implied_units",
        "asm_unique_internal_kmers", "solid_single_copy_markers", "frac_collapsed_variant_kmers",
        "median_read_cn_asm_unique_kmers",
        "hifi_strict_tiling_f2f", "hifi_largest_tile_bp", "ont_strict_tiling_f2f", "ont_largest_tile_bp",
        "ont_zero_windows_100kb", "ont_marker_spanning_reads",
        "ont_anchor_DJ_n", "ont_anchor_DJ_max_ext_bp", "ont_anchor_PJ_n", "ont_anchor_PJ_max_ext_bp",
        "ont_anchor_spanning_reads", "ont_anchor_span_distance_bp", "ont_lower_bound_bp", "ont_lower_bound_units",
        "optical_spanning_molecules", "optical_implied_len_bp", "optical_lower_bound_bp", "verdict"]
with open(f"{T}/rdna_per_array.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for aid in A:
        a, d, m, h_, o_, op = A[aid], dep[aid], mk[aid], th[aid], to[aid], opt.get(aid, {})
        an = anc.get(aid, {})
        dj, pj = an.get("DJ", {}), an.get("PJ", {})
        L = int(a["array_len_bp"])
        lb = max(int(o_["lower_bound_bp"]), int(dj.get("lower_bound_len_bp") or 0) if dj else 0)
        span_n = int(o_["n_spanning_reads"]) + 0
        anc_span = int(dj.get("n_spanning", 0) or 0) if dj else 0
        osp = int(op.get("mol_span_best", 0) or 0)
        if (span_n or anc_span) and osp:
            verdict = "complete: spanned by ONT read(s) and optical molecule(s)"
        elif span_n or anc_span:
            verdict = "complete: spanned by ONT read(s)"
        elif osp:
            verdict = "length supported by optical molecule(s); not tiled by unique-marker reads"
        else:
            verdict = "lower bound: no spanning molecule/read"
        row = [aid, "pat" if a["hap"] == "hap1" else "mat", L, a["n_full_units"], a["n_coding_units"],
               d["hifi_q0_depth_ratio"], d["ont_q0_depth_ratio"], d["ont_q0_implied_units"],
               m["asm_unique_internal_kmers"], m["solid_single_copy"], m["frac_collapsed"],
               m["median_read_cn_of_asm_unique_internal"],
               h_["strict_tiling_flank_to_flank"], h_["largest_tile_bp_inside_array"],
               o_["strict_tiling_flank_to_flank"], o_["largest_tile_bp_inside_array"],
               o_["windows100kb_zero_placed"], o_["n_spanning_reads"],
               dj.get("n_anchored", ""), dj.get("max_ext_bp", ""), pj.get("n_anchored", ""), pj.get("max_ext_bp", ""),
               dj.get("n_spanning", ""), dj.get("span_distance_bp_median", ""), lb, f"{lb/UNIT:.1f}",
               op.get("mol_span_best", ""), op.get("mol_span_implied_len_bp", ""), op.get("mol_lower_bound_chrU_bp", ""),
               verdict]
        f.write("\t".join(map(str, row)) + "\n")
print("ok")
