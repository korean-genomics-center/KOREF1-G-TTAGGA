#!/usr/bin/env python3
"""Known-issues BEDs from the >=2-tool concordant error set, plus summary stats.

Run after run_errset.sh. Uses the same env as the error-set scripts:
  FLAGGER_RUN (orig|run02), NUCFLAG_SEXFIX (0|1), ERRSET_DIR (holds error_bins_100kb.tsv,
  fig2_error_regions.tsv). Writes into $ERRSET_DIR/known_issues/:

  known_issues.hap{1,2}.loci.bed         one row per concordant locus (merged 100 kb bins;
                                         same 153/157-locus unit as Figure 16)
  known_issues.hap{1,2}.called_bases.bed called bases (union of tool intervals clipped to
                                         concordant bins; the 13.5 Mb unit of the text)
  flagger_hifi_ont_intersect.hap{1,2}.bed  HiFi(Err|Col) AND ONT(Err|Col) Flagger bases
  summary.tsv                            counts quoted in the manuscript / README

Coordinates: per-haplotype FASTA naming (FinalASM.KOREF_S1.Trio_Specific.hap{N}.Reordered.fasta):
chr1..chr22 on both haplotypes, chrY on hap1 (paternal), chrX on hap2 (maternal).
Diploid 46-contig names map as chrN_Hap{N} -> chrN on hap N; chrY -> hap1 chrY; chrX -> hap2 chrX.
"""
import os
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_error_bins as be                                   # noqa: E402
from build_error_bins import ERRSET_DIR, NUCFLAG_DIR, NUCFLAG_BAD, SEX_CHR_BY_HAP, NUCFLAG_SEXFIX  # noqa: E402
from build_fig2_tracks import merge, subtract, cov, annotation  # noqa: E402
import figure_utils_run02 as fu                                 # noqa: E402

OUT = ERRSET_DIR / "known_issues"
OUT.mkdir(exist_ok=True)
MIN_FRAC, MIN_TOOLS = 0.01, 2
ACRO = {"chr13", "chr14", "chr15", "chr21", "chr22"}
CLASSES = ("rDNA", "satellite", "SD", "telomere", "unique")
HAPNAME = {1: "P", 2: "M"}


def typed_intervals(hap):
    """[(chr, s, e, tool, type)] for every tool, same filters as build_error_bins."""
    iv = []
    for plat in ("HiFi", "ONT"):
        df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[plat][hap], hap=hap)
        df = df[df["label"].isin(["Err", "Col"])]
        t = {"Err": "erroneous", "Col": "collapsed"}
        iv += [(c, int(s), int(e), "Flagger", t[l])
               for c, s, e, l in zip(df["chr"], df["start"], df["end"], df["label"])]
    iv += [(c, s, e, "GCI", "zero_coverage") for c, s, e in be.gci_intervals(hap)]
    for f, t in (("locER_out/out_final.CRE.bed", "craq_regional"), ("strER_out/out_final.CSE.bed", "craq_structural")):
        iv += [(c, s, e, "CRAQ", t) for c, s, e in be._bed3(be.CRAQ_DIR / f"Hap{hap}/runAQI_out/{f}")]
    tmap = {"misjoin": "misjoin", "collapse": "collapsed", "false_dup": "false_duplication"}
    for plat in ("HiFi", "ONT"):
        f = NUCFLAG_DIR / f"{plat}_minimap2_lrhqae_secphase.all_hap_chr46.nucflag.misassemblies.bed"
        for line in open(f):
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5 or p[3] not in NUCFLAG_BAD:
                continue
            if not (p[0].endswith(f"_Hap{hap}") or (NUCFLAG_SEXFIX and p[0] == SEX_CHR_BY_HAP[hap])):
                continue
            s, e = int(p[1]), int(p[2])
            iv.append((p[0].replace(f"_Hap{hap}", ""), s, max(e, s + 1), "NucFlag", tmap[p[3]]))
    return iv


def clip(ivs, keep):
    """intersection of merged lists"""
    return merge([(max(s, ks), min(e, ke)) for s, e in ivs for ks, ke in keep if min(e, ke) > max(s, ks)])


def main():
    bins = pd.read_csv(ERRSET_DIR / "error_bins_100kb.tsv", sep="\t")
    con = bins[(bins["error_frac"] > MIN_FRAC) & (bins["n_tools"] >= MIN_TOOLS)]
    reg = pd.read_csv(ERRSET_DIR / "fig2_error_regions.tsv", sep="\t")
    summ = []
    S = lambda k, h, v: summ.append((k, h, v))  # noqa: E731

    tot = {"called": 0, "asm": 0, "acro": 0, "chr22": 0, "flagger_called": 0}
    for hap in (1, 2):
        ann = annotation(hap)
        fai = fu.fasta_lengths_from_fai(fu.hap_path(hap, "fai"))
        typed = typed_intervals(hap)
        by_tool_chr = defaultdict(list)
        for c, s, e, tool, typ in typed:
            by_tool_chr[(c, tool, typ)].append((s, e))
        by_tool_chr = {k: merge(v) for k, v in by_tool_chr.items()}
        union = be.merge([(c, s, e) for c, s, e, _, _ in typed])
        cb = defaultdict(list)
        for _, r in con[con["hap"] == hap].iterrows():
            cb[r["chr"]].append((int(r["start"]), int(r["end"]), r["tools"]))

        loci_rows, base_rows = [], []
        hreg = reg[reg["hap"] == hap].sort_values(["chr", "start"])
        # order loci by karyotype
        hreg = hreg.assign(_o=hreg["chr"].map(fu.CHR_ORDER)).sort_values(["_o", "start"])
        hap_called = 0
        n_with_flagger = n_flagger_needed = 0
        cls_tot = defaultdict(int)
        for i, (_, r) in enumerate(hreg.iterrows(), 1):
            c, ls, le = r["chr"], int(r["start"]), int(r["end"])
            assert c in fai and le <= fai[c], (c, le)
            kb = [(s, e) for s, e, _ in cb[c] if s >= ls and e <= le]
            tools = sorted({t for s, e, ts in cb[c] if s >= ls and e <= le for t in ts.split(",")},
                           key=["Flagger", "GCI", "CRAQ", "NucFlag"].index)
            called = clip(union.get(c, []), merge(kb))
            a = ann[c]
            rd, sat, sd = a["rdna"], a["sat"], a["sd"]
            tel = subtract(subtract(subtract(a["tel"], rd), sat), sd)
            uniq = subtract(subtract(subtract(subtract([(0, a["len"])], rd), sat), sd), tel)
            cls_iv = dict(zip(CLASSES, (rd, sat, sd, tel, uniq)))
            cbp = {k: sum(cov(v, s, e) for s, e in called) for k, v in cls_iv.items()}
            for k in CLASSES:
                cls_tot[k] += cbp[k]
            ncalled = sum(e - s for s, e in called)
            hap_called += ncalled
            region_class = max(CLASSES, key=lambda k: cbp[k])
            types = sorted({typ for (cc, tool, typ), ivs in by_tool_chr.items()
                            if cc == c and clip(ivs, called)})
            lid = f"KI_{HAPNAME[hap]}_{i:03d}"
            n_with_flagger += "Flagger" in tools
            n_flagger_needed += ("Flagger" in tools and len(tools) == 2)
            loci_rows.append((c, ls, le, ",".join(types), len(tools), ".", lid, ",".join(tools),
                              region_class, ncalled, *[cbp[k] for k in CLASSES], int(r["max_tools"])))
            for s, e in called:
                bcls = max(CLASSES, key=lambda k: cov(cls_iv[k], s, e))
                base_rows.append((c, s, e, lid, bcls))
            if c in ACRO:
                tot["acro"] += ncalled
            if c == "chr22":
                tot["chr22"] += ncalled
            # bases contributed by Flagger inside the concordant bins of this locus
            fl = merge([iv for (cc, tool, typ), ivs in by_tool_chr.items()
                        if cc == c and tool == "Flagger" for iv in ivs])
            tot["flagger_called"] += sum(e - s for s, e in clip(fl, merge(kb)))

        hdr = ("#chrom\tstart\tend\tname(error_types)\tscore(n_tools)\tstrand\tlocus_id\ttools\t"
               "region_class\tcalled_bp\t" + "\t".join(f"{k}_bp" for k in CLASSES) + "\tmax_tools_per_100kb_bin\n")
        with open(OUT / f"known_issues.hap{hap}.loci.bed", "w") as fh:
            fh.write(hdr)
            for row in loci_rows:
                fh.write("\t".join(map(str, row)) + "\n")
        with open(OUT / f"known_issues.hap{hap}.called_bases.bed", "w") as fh:
            fh.write("#chrom\tstart\tend\tlocus_id\tregion_class\n")
            for row in base_rows:
                fh.write("\t".join(map(str, row)) + "\n")

        asm = sum(a["len"] for a in ann.values())
        err_bins_bp = con[con["hap"] == hap]["error_bp"].sum()
        tot["called"] += hap_called
        tot["asm"] += asm
        S("loci", hap, len(loci_rows))
        S("loci_span_Mb", hap, round(sum(r[2] - r[1] for r in loci_rows) / 1e6, 3))
        S("called_Mb", hap, round(hap_called / 1e6, 3))
        S("error_free_pct_fig3_subtitle", hap, round(100 * (1 - err_bins_bp / asm), 2))
        S("loci_needing_Flagger(n_tools==2)", hap, n_flagger_needed)
        for k in CLASSES:
            S(f"called_Mb.{k}", hap, round(cls_tot[k] / 1e6, 3))
            S(f"loci_region_class.{k}", hap, sum(r[8] == k for r in loci_rows))
        for t in ("Flagger", "GCI", "CRAQ", "NucFlag"):
            S(f"loci_with_{t}", hap, sum(t in r[7].split(",") for r in loci_rows))
        S("loci_on_sex_chr", hap, sum(r[0] in ("chrX", "chrY") for r in loci_rows))

        # ---- HiFi AND ONT Flagger intersection ----
        lab = {}
        for plat in ("HiFi", "ONT"):
            df = fu.load_flagger_bed(fu.PATH_FLAGGER_BED[plat][hap], hap=hap)
            for L in ("Err", "Dup", "Col"):
                d = defaultdict(list)
                for c, s, e in zip(df[df.label == L]["chr"], df[df.label == L]["start"], df[df.label == L]["end"]):
                    d[c].append((int(s), int(e)))
                lab[(plat, L)] = {c: merge(v) for c, v in d.items()}
        def u(plat, Ls):
            d = defaultdict(list)
            for L in Ls:
                for c, v in lab[(plat, L)].items():
                    d[c] += v
            return {c: merge(v) for c, v in d.items()}
        rows = []
        for Ls, tag in ((("Err", "Col"), "ErrCol"), (("Err", "Dup", "Col"), "ErrDupCol")):
            h_, o_ = u("HiFi", Ls), u("ONT", Ls)
            inter = {c: clip(h_[c], o_[c]) for c in h_ if c in o_}
            bp = sum(e - s for v in inter.values() for s, e in v)
            S(f"flagger_HiFi_and_ONT_{tag}_Mb", hap, round(bp / 1e6, 3))
            S(f"flagger_HiFi_{tag}_Mb", hap, round(sum(e - s for v in h_.values() for s, e in v) / 1e6, 3))
            S(f"flagger_ONT_{tag}_Mb", hap, round(sum(e - s for v in o_.values() for s, e in v) / 1e6, 3))
            if tag == "ErrCol":
                for c in sorted(inter, key=lambda x: fu.CHR_ORDER[x]):
                    for s, e in inter[c]:
                        hl = ",".join(L for L in Ls if clip(lab[("HiFi", L)].get(c, []), [(s, e)]))
                        ol = ",".join(L for L in Ls if clip(lab[("ONT", L)].get(c, []), [(s, e)]))
                        rows.append((c, s, e, f"HiFi:{hl}|ONT:{ol}"))
                same = sum(e - s for c, s, e, n in rows if n in ("HiFi:Err|ONT:Err", "HiFi:Col|ONT:Col"))
                S("flagger_HiFi_and_ONT_same_label_Mb", hap, round(same / 1e6, 3))
                S("flagger_HiFi_and_ONT_ErrCol_n_intervals", hap, len(rows))
        with open(OUT / f"flagger_hifi_ont_intersect.hap{hap}.bed", "w") as fh:
            fh.write("#chrom\tstart\tend\tname(HiFi_labels|ONT_labels)\n")
            for row in rows:
                fh.write("\t".join(map(str, row)) + "\n")

    S("loci", "diploid", sum(v for k, h, v in summ if k == "loci"))
    S("called_Mb", "diploid", round(tot["called"] / 1e6, 3))
    S("called_pct_of_assembly", "diploid", round(100 * tot["called"] / tot["asm"], 3))
    S("acrocentric_called_Mb", "diploid", round(tot["acro"] / 1e6, 2))
    S("acrocentric_pct_of_called", "diploid", round(100 * tot["acro"] / tot["called"], 1))
    S("chr22_called_Mb", "diploid", round(tot["chr22"] / 1e6, 2))
    S("chr22_pct_of_called", "diploid", round(100 * tot["chr22"] / tot["called"], 1))
    S("flagger_called_Mb_within_concordant_bins", "diploid", round(tot["flagger_called"] / 1e6, 3))
    pd.DataFrame(summ, columns=["metric", "hap", "value"]).to_csv(OUT / "summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ, columns=["metric", "hap", "value"]).to_string(index=False))


if __name__ == "__main__":
    main()
