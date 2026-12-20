#!/usr/bin/env python3
"""
Per-round, per-haplotype polishing edit counts for the KOREF1 T2T diploid assembly.

Read-only on Results/. Writes only to ../results/.

Inputs
  results/consensus_runs_all.tsv   (from 01_parse_consensus_logs.sh; bcftools consensus scripts + "Applied N variants")
  results/verify_fasta_identity_and_lengths.tsv (from 03_*.sh SGE job; R8.SV copy check + R8.SV_SNV lengths)
Outputs
  results/polishing_edits_by_round.tsv
  results/manual_replacements_detail.tsv   (one row per accepted manual replacement)
  results/manual_source_counts.tsv
  results/assembly_lengths_by_stage.tsv
"""
import csv, gzip, os, sys
from collections import Counter, OrderedDict

BASE = "/path/to/KOREF/Results/KOREF_Assembly/Polishing"
RF = f"{BASE}/Reference_Fasta"
MP = f"{BASE}/Manual_Polishing"
OUTDIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
HAPLAB = {1: "hap1 (paternal)", 2: "hap2 (maternal)"}
SV_MIN = 50  # |len(ALT)-len(REF)| >= 50 bp counted as SV-size

# ---------- applied bcftools-consensus runs (chosen because output FASTA mtime == job finish time, see README) ----------
APPLIED = [
    # order, round, step, script_id template ({h}=1/2), final fasta (stage name)
    (1, "R1", "SV",  "Bcftools_Consensus.Polish_R1.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1757475635", "R1.SV"),
    (2, "R1", "SNV", "Bcftools_Consensus.Round1.Hap{h}.SNVcall.1758045919", "R1.SV_SNV"),
    (3, "R2", "SV",  "Bcftools_Consensus.Polish_R2.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1758280850", "R2.SV"),
    (4, "R2", "SNV", "Bcftools_Consensus.Round2.Hap{h}.SNVcall.1758700512", "R2.SV_SNV"),
    (5, "R3", "SV",  "Bcftools_Consensus.Polish_R3.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1758812298", "R3.SV"),
    (6, "R3", "SNV", "Bcftools_Consensus.Round3.Hap{h}.SNVcall.1759310135", "R3.SV_SNV"),
    (7, "R4", "SV",  "Bcftools_Consensus.Polish_R4.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.1759560487", "R4.SV"),
    (8, "R4", "SNV", "Bcftools_Consensus.Round4.Hap{h}.SNVcall.1760021935", "R4.SV_SNV"),
    (12, "R8", "SV", "Bcftools_Consensus.Polish_R8.Hap{h}.SVcall.From_Sniffles2.ONT_HiFi_CallMerged.Merfin_polish.polish.1760864365", "R8.SV"),
    (13, "R8", "SNV", "Bcftools_Consensus.Round8.Hap{h}.SNVcall.1761479938", "R8.SV_SNV"),
]

# ---------- manual rounds (After_Round4 lineage = the one that feeds R8) ----------
MANUAL = [
    # order, round, prev-stage prefix, hamming tag, extra_range, output stage
    (9,  "R5", "Polish_R4.SV_SNV", "hamming0.05", 25,  "R5.Man"),
    (10, "R6", "Polish_R5.Man",    "hamming0.05", 100, "R6.Man"),
    (11, "R7", "Polish_R6.Man",    "hamming1",    250, "R7.Man"),
]

PFX = "PolishedASM.KOREF_S1.Trio_Specific.UpperCase"
STAGE_FASTA = {
    "Gapclosed": f"{RF}/Gapclosed_Fasta/CuratedGapclosedASM.KOREF_S1.Trio_Specific.UpperCase.hap{{h}}.fasta",
    **{f"R{r}.{s}": f"{RF}/Round{r}.{s}_Polished_Fasta/{PFX}.Polish_R{r}.{s}.hap{{h}}.fasta"
       for r in (1, 2, 3, 4, 8) for s in ("SV", "SV_SNV")},
    **{f"R{r}.Man": f"{RF}/Manual_Polishing/After_Round4/Round{r}.Manual_Polished_Fasta/{PFX}.Polish_R{r}.Man.hap{{h}}.fasta"
       for r in (5, 6, 7)},
}
STAGE_ORDER = ["Gapclosed", "R1.SV", "R1.SV_SNV", "R2.SV", "R2.SV_SNV", "R3.SV", "R3.SV_SNV", "R4.SV", "R4.SV_SNV",
               "R5.Man", "R6.Man", "R7.Man", "R8.SV", "R8.SV_SNV"]


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def stage_length(stage, h, extra_len):
    fa = STAGE_FASTA[stage].format(h=h)
    fai = fa + ".fai"
    if os.path.exists(fai):
        with open(fai) as f:
            return sum(int(l.split("\t")[1]) for l in f), "fai"
    if fa in extra_len:
        return extra_len[fa], "streamed(SGE)"
    return None, "NA"


def classify_vcf(path):
    """Classify records that bcftools consensus -H A would apply (GT with >=1 non-ref allele)."""
    c = Counter()
    net = ins = dele = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            ref, alts = t[3], t[4].split(",")
            c["records"] += 1
            gt = t[9].split(":")[0] if len(t) > 9 else "1"
            idx = [int(a) for a in gt.replace("|", "/").split("/") if a not in (".", "")]
            nz = [a for a in idx if a > 0]
            if not nz:
                c["not_applied_gt"] += 1
                continue
            alt = alts[max(nz) - 1]
            if alt.startswith("<") or alt == "*":
                c["symbolic"] += 1
                continue
            d = len(alt) - len(ref)
            net += d
            if d > 0:
                ins += d
            elif d < 0:
                dele += -d
            if d == 0:
                c["snv" if len(ref) == 1 else "mnp"] += 1
            elif abs(d) >= SV_MIN:
                c["sv"] += 1
            else:
                c["indel"] += 1
            c["applied"] += 1
    return c, net, ins, dele


def main():
    runs = {r["script_id"]: r for r in read_tsv(f"{OUTDIR}/consensus_runs_all.tsv")}
    extra_len, copycheck = {}, {}
    vpath = f"{OUTDIR}/verify_fasta_identity_and_lengths.tsv"
    if os.path.exists(vpath):
        for r in read_tsv(vpath):
            if r["check"] == "total_seq_length":
                extra_len[r["file_a"]] = int(r["result"])
            else:
                copycheck[r["hap"]] = r["result"]

    lengths = {(s, h): stage_length(s, h, extra_len) for s in STAGE_ORDER for h in (1, 2)}
    with open(f"{OUTDIR}/assembly_lengths_by_stage.tsv", "w") as fw:
        fw.write("stage\thaplotype\ttotal_length_bp\tsource\tfasta\n")
        for s in STAGE_ORDER:
            for h in (1, 2):
                L, src = lengths[(s, h)]
                fw.write(f"{s}\thap{h}\t{L if L is not None else 'NA'}\t{src}\t{STAGE_FASTA[s].format(h=h)}\n")

    def delta(stage, h):
        i = STAGE_ORDER.index(stage)
        a, b = lengths[(STAGE_ORDER[i - 1], h)][0], lengths[(stage, h)][0]
        return None if a is None or b is None else b - a

    rows = []
    # ---- automated steps ----
    for order, rnd, step, sid_t, stage in APPLIED:
        for h in (1, 2):
            sid = sid_t.format(h=h)
            run = runs[sid]
            vcf = run["vcf"]
            c, net, ins, dele = classify_vcf(vcf)
            applied_log = run["applied_variants"]
            d = delta(stage, h)
            checks = [f"bcftools log 'Applied {applied_log} variants'",
                      f"VCF records={c['records']}, GT-applied={c['applied']}"]
            ok_count = str(c["applied"]) == applied_log
            ok_len = (d == net)
            checks.append(f"FASTA length delta vs previous stage={d if d is not None else 'NA'} "
                          f"({'matches' if ok_len else 'MISMATCH/NA'} VCF net)")
            if c["mnp"]:
                checks.append(f"{c['mnp']} MNP(s) counted under n_snv")
            if c["not_applied_gt"] or c["symbolic"]:
                checks.append(f"skipped: GT-ref={c['not_applied_gt']}, symbolic={c['symbolic']}")
            checks.append(f"inserted={ins} bp, deleted={dele} bp")
            if rnd == "R8" and step == "SV":
                cc = copycheck.get(f"hap{h}", "not-checked")
                checks.append(f"final Round8.SV fasta is a copy of Test_merfin_mode/polish.polish output (cmp: {cc})")
            conf = "high" if ok_count and ok_len else "medium"
            if rnd == "R8" and step == "SV" and copycheck.get(f"hap{h}") != "identical":
                conf = "medium"
            rows.append(OrderedDict(order=order, round=rnd, step=step, haplotype=HAPLAB[h],
                                    n_edits=c["applied"], n_snv=c["snv"] + c["mnp"], n_indel=c["indel"],
                                    n_sv_or_replacement=c["sv"], net_bp_change=net, applied_file=vcf,
                                    confidence=conf, note="; ".join(checks + [f"script={sid}.sh"])))

    # ---- manual steps ----
    detail = open(f"{OUTDIR}/manual_replacements_detail.tsv", "w")
    detail.write("round\thaplotype\tregion\tchr\tlowqv_start\tlowqv_end\toriginal_len\treplace_len\tdelta_bp\t"
                 "asmname\tsource_group\tfront_anchor_len\ttail_anchor_len\tfront_anchor_idy\ttail_anchor_idy\tQV\n")
    srcfw = open(f"{OUTDIR}/manual_source_counts.tsv", "w")
    srcfw.write("round\thaplotype\tsource_group\tasmname\tn\n")

    def group(a):
        if a.startswith("Hifiasm_Binned_ALT"):
            return "hifiasm_ALT_HiFi"
        if a.startswith("Hifiasm_Binned_HiFi"):
            return "hifiasm_HiFi"
        if a.startswith("Flye_Binned_HiFi"):
            return "Flye_HiFi"
        if a.startswith("Flye_Binned_ONT"):
            return "Flye_ONT"
        return "other"

    for order, rnd, prev, ham, er, stage in MANUAL:
        rdir = f"{MP}/Round{rnd[1:]}_afterR4"
        for h in (1, 2):
            info = (f"{rdir}/Anchored_Sequence_for_Polishing/Anchored_Sequence.KOREF_S1.Trio_Specific.UpperCase."
                    f"{prev}.hap{h}.sequence.with_anchor.qv_improved.{ham}.unseen_unique.selected.info.tsv")
            regf = (f"{rdir}/Collect_LowQV_Region/LowQVRegion.KOREF_S1.Trio_Specific.UpperCase.{prev}.hap{h}"
                    f".QV_per_window.k31.chunked.2000.qv_less60.extra_range{er}.region.tsv")
            regs = {f"::{r['chr']}:{r['range_start']}-{r['range_end']}": r for r in read_tsv(regf)}
            sel = read_tsv(info)
            n = len(sel)
            orig = repl = 0
            srcs, srcg = Counter(), Counter()
            idys = []
            for s in sel:
                rg = regs[s["region"]]
                ol = int(rg["lowqv_end"]) - int(rg["lowqv_start"])
                rl = int(s["replace_len"])
                orig += ol
                repl += rl
                srcs[s["asmname"]] += 1
                g = group(s["asmname"])
                srcg[g] += 1
                idys += [float(s["front_anchor_idy"]), float(s["tail_anchor_idy"])]
                detail.write("\t".join(map(str, [rnd, f"hap{h}", s["region"], rg["chr"], rg["lowqv_start"],
                                                 rg["lowqv_end"], ol, rl, rl - ol, s["asmname"], g,
                                                 s["front_anchor_len"], s["tail_anchor_len"], s["front_anchor_idy"],
                                                 s["tail_anchor_idy"], s["QV"]])) + "\n")
            for a, k in sorted(srcs.items()):
                srcfw.write(f"{rnd}\thap{h}\t{group(a)}\t{a}\t{k}\n")
            net = repl - orig
            d = delta(stage, h)
            ok_len = (d == net)
            note = [f"selected candidate contigs (n regions={n}) from {os.path.basename(info)}",
                    f"original bp replaced={orig}, inserted replacement bp={repl}",
                    "sources: " + ", ".join(f"{k}={v}" for k, v in sorted(srcg.items(), key=lambda x: -x[1])),
                    f"anchor identity of accepted candidates: min={min(idys):.6f}, max={max(idys):.6f}" if idys else "",
                    f"FASTA length delta vs previous stage={d} ({'matches' if ok_len else 'MISMATCH'})",
                    f"low-QV regions considered={len(regs)}; filter tag={ham}, extra_range={er}"]
            rows.append(OrderedDict(order=order, round=rnd, step="manual", haplotype=HAPLAB[h],
                                    n_edits=n, n_snv="NA", n_indel="NA", n_sv_or_replacement=n,
                                    net_bp_change=net, applied_file=info,
                                    confidence="high" if ok_len else "medium",
                                    note="; ".join(x for x in note if x)))
    detail.close()
    srcfw.close()

    rows.sort(key=lambda r: (r["order"], r["haplotype"]))
    cols = list(rows[0].keys())
    with open(f"{OUTDIR}/polishing_edits_by_round.tsv", "w") as fw:
        fw.write("\t".join(cols) + "\n")
        for r in rows:
            fw.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {len(rows)} rows")


if __name__ == "__main__":
    main()
