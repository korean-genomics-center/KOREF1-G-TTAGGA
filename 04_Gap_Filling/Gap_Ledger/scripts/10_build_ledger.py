#!/usr/bin/env python3
"""10_build_ledger.py - lift every gap to the final assembly, annotate its context, assign the closing strategy.

Inputs : work/gaps_tracked.tsv, work/flanks/flanks.tsv, work/flanks/flanks.vs_final.paf (02-04),
         work/final_intervals.tsv (07 + 09: exact gap-closed interval lifted to the final assembly = primary coordinates),
         final-assembly annotation (read-only, as in analysis 25):
           AlphaAnnotation cenSat BED (rDNA = records named rDNA; all other records = CenSat incl. ct),
           BISER SD merged BED (err_lt10), RepeatMasker rm.bed (all classes), Reordered .fai
Outputs: results/gap_ledger.tsv              one row per gap of the pre-gap-closing scaffold (46)
         results/process_internal_gaps.tsv   gaps created and closed inside the process (placeholders, donor N-runs)
         results/summary_by_strategy.tsv, results/summary_by_context.tsv, results/strategy_x_context.tsv
         results/summary_by_round.tsv
Primary lift: exact interval in the gap-closed FASTA (07) projected through a whole-genome gap-closed -> final
  alignment (08, 09). Cross-check lift (flank_* columns): flanks of 10, 50 and 200 kb (each stopped at a neighbouring N-run) mapped with minimap2 -x asm5 to the
  final assembly of the same haplotype (FinalASM...hapN.Reordered.fasta; coordinates identical to chrN_HapN of the
  diploid FASTA). A flank is 'placed' when its best alignment that reaches the gap-side end of the flank (within
  1 kb) lies on the expected chromosome with MAPQ >= 5 and >= 2 kb aligned. The smallest flank size at which both
  flanks are placed (same strand, in order) is used; its size is reported in flank_bp. Gap interval in final coordinates =
  from the end of the left flank to the start of the right flank (strand aware). Terminal gaps (chr13_Hap1 p-end,
  chr15_Hap2 q-end) run from the chromosome end to the single draft-side flank.
Context: window = lifted interval +/- 10 kb. Mutually exclusive bp partition in the priority order
  rDNA > CenSat > AcroPArm > SD > TeloSubtelo > OtherRepeat > Unique (first five as analysis 25; OtherRepeat =
  RepeatMasker-annotated bp not in the earlier classes). context_class = first class in priority order holding
  >= 25% of the window; if none does, the class with the largest share.
"""
import csv, os
from pathlib import Path
from collections import defaultdict, OrderedDict

R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
KA = f"{R}/Results/KOREF_Assembly"
L = str(Path(__file__).resolve().parents[1])
RES = f"{L}/results"
os.makedirs(RES, exist_ok=True)
WIN = 10_000
ACRO = {"chr13", "chr14", "chr15", "chr21", "chr22"}
CLASSES = ["rDNA", "CenSat", "AcroPArm", "SD", "TeloSubtelo", "OtherRepeat", "Unique"]
THRESH = 0.25
P = "FinalASM.KOREF_S1.Trio_Specific"


def final_name(hap, c):
    if c in ("chrX", "chrY"):
        return c
    return f"{c}_{'Hap1' if hap == 'hap1' else 'Hap2'}"


def ann_paths(hap):
    H = hap.capitalize()
    return dict(
        fai=f"{KA}/Final_Assembly/{P}.{hap}.Reordered.fasta.fai",
        censat=f"{KA}/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/{H}/{P}.{hap}.Reordered.fasta.rm.cenSat.bed",
        sd=f"{KA}/Repeat_Annotation/Segmental_Duplication/Biser/{H}/{P}.{hap}.Reordered.masked.SD.check_overlap.filt_overlap_50.err_lt10.merged.bed",
        rm=f"{KA}/Repeat_Annotation/RepeatMasker/{H}/{P}.{hap}.Reordered.fasta.rm.bed",
    )


# ------------------------------------------------------------------ interval helpers
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def clip(iv, s, e):
    return merge([[max(a, s), min(b, e)] for a, b in iv if a < e and b > s])


def subtract(a, b):
    out = []
    for s, e in a:
        cur = s
        for bs, be in b:
            if be <= cur or bs >= e:
                continue
            if bs > cur:
                out.append([cur, bs])
            cur = max(cur, be)
            if cur >= e:
                break
        if cur < e:
            out.append([cur, e])
    return out


def bp(iv):
    return sum(e - s for s, e in iv)


# ------------------------------------------------------------------ load
def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


gaps = OrderedDict((r["gap_id"], r) for r in read_tsv(f"{L}/work/gaps_tracked.tsv"))
flanks = {r["gap_id"]: r for r in read_tsv(f"{L}/work/flanks/flanks.tsv")}
aln = defaultdict(list)
for l in open(f"{L}/work/flanks/flanks.vs_final.paf"):
    p = l.rstrip("\n").split("\t")
    tags = dict((t[:2], t[5:]) for t in p[12:])
    aln[p[0]].append(dict(qlen=int(p[1]), qs=int(p[2]), qe=int(p[3]), strand=p[4], t=p[5], tlen=int(p[6]),
                          ts=int(p[7]), te=int(p[8]), match=int(p[9]), alen=int(p[10]), mapq=int(p[11]),
                          tp=tags.get("tp", "")))


SIZES = [10000, 50000, 200000]
MIN_MAPQ = 5
END_TOL = 1000      # the hit must reach the gap-side end of the flank to within 1 kb
MIN_PIECE = 2000


def best_hit(q, expect, side):
    """best alignment of flank q that reaches its gap-side end on the expected chromosome"""
    hits = sorted(aln.get(q, []), key=lambda a: -a["match"])
    if not hits:
        return None, "no_alignment"
    end_ok = [h for h in hits if (h["qe"] >= h["qlen"] - END_TOL if side == "L" else h["qs"] <= END_TOL)]
    cand = [h for h in end_ok if h["t"] == expect]
    if not cand:
        top = (end_ok or hits)[0]
        return None, f"other_chrom:{top['t']}" if top["t"] != expect else "gap_end_unaligned"
    b = cand[0]
    if b["mapq"] < MIN_MAPQ:
        return b, "low_mapq"
    if b["qe"] - b["qs"] < MIN_PIECE:
        return b, "short_piece"
    return b, "placed"


def boundary(h, side):
    """final-coordinate position of the gap-side end of a flank"""
    if side == "L":   # gap-side = 3' end of left flank
        return (h["te"] + (h["qlen"] - h["qe"])) if h["strand"] == "+" else (h["ts"] - (h["qlen"] - h["qe"]))
    return (h["ts"] - h["qs"]) if h["strand"] == "+" else (h["te"] + h["qs"])


def lift_one(gid, g, sz):
    exp = g["chrom"]                       # target names in hapN.Reordered are chrN
    res = dict(final_chrom=final_name(g["hap"], g["chrom"]), final_start="", final_end="", filled_len_final="",
               lift_status="", L_status="", R_status="", L_mapq="", R_mapq="", strand="", flank_bp=sz)
    hL, sL = best_hit(f"{gid}|L|{sz}", exp, "L") if f"{gid}|L|{sz}" in aln else (None, "no_flank")
    hR, sR = best_hit(f"{gid}|R|{sz}", exp, "R") if f"{gid}|R|{sz}" in aln else (None, "no_flank")
    res.update(L_status=sL, R_status=sR, L_mapq=hL["mapq"] if hL else "", R_mapq=hR["mapq"] if hR else "")
    term = g["position"]
    if term == "p-terminal":               # chr13_Hap1 p-end: the left side is the 30-bp pseudo-telomere
        if sR == "placed":
            b = boundary(hR, "R")
            s, e = (0, b) if hR["strand"] == "+" else (b, hR["tlen"])
            res.update(final_start=s + 1, final_end=e, filled_len_final=e - s, strand=hR["strand"],
                       lift_status="placed_terminal(draft-side flank)")
        return res
    if term == "q-terminal":               # chr15_Hap2 q-end: the right side is the added local contig
        if sL == "placed":
            b = boundary(hL, "L")
            s, e = (b, hL["tlen"]) if hL["strand"] == "+" else (0, b)
            res.update(final_start=s + 1, final_end=e, filled_len_final=e - s, strand=hL["strand"],
                       lift_status="placed_terminal(draft-side flank)")
        return res
    if sL == "placed" and sR == "placed":
        if hL["strand"] != hR["strand"]:
            res["lift_status"] = "flanks_discordant_strand"; return res
        bL, bR = boundary(hL, "L"), boundary(hR, "R")
        s, e = (bL, bR) if hL["strand"] == "+" else (bR, bL)
        if e - s < -WIN:
            res["lift_status"] = "flanks_out_of_order"; return res
        res.update(final_start=s + 1, final_end=e, filled_len_final=e - s, strand=hL["strand"], lift_status="placed")
    elif sL == "placed" or sR == "placed":
        h, side = (hL, "L") if sL == "placed" else (hR, "R")
        b = boundary(h, side)
        res.update(final_start=b + 1, final_end=b, strand=h["strand"], lift_status=f"one_flank_only({side})")
    else:
        res["lift_status"] = "unplaced"
    return res


lift = {}
for gid, g in gaps.items():
    tries = [lift_one(gid, g, sz) for sz in SIZES]
    ok = [t for t in tries if t["lift_status"].startswith("placed")]
    lift[gid] = ok[0] if ok else next((t for t in tries if t["lift_status"].startswith("one_flank")), tries[-1])

# primary coordinates: exact gap-closed interval (07) lifted through the whole-genome alignment (09);
# the flank lift above is kept as an independent cross-check
fin = {r["gap_id"]: r for r in read_tsv(f"{L}/work/final_intervals.tsv")}
for gid, r in lift.items():
    f = fin[gid]
    r["flank_start"], r["flank_end"], r["flank_len"], r["flank_status"] = \
        r["final_start"], r["final_end"], r["filled_len_final"], r["lift_status"]
    r["gc_start"], r["gc_end"], r["gc_len"] = int(f["gc_start0"]) + 1, f["gc_end"], f["gc_len"]
    if f["final_len"] != "":
        r["final_start"], r["final_end"], r["filled_len_final"] = int(f["final_start0"]) + 1, int(f["final_end"]), int(f["final_len"])
        r["lift_status"] = "lifted(gap-closed interval via whole-genome alignment)"
    else:
        r["final_start"] = r["final_end"] = r["filled_len_final"] = ""
        r["lift_status"] = "not_lifted:" + f["lift_note"]
    if r["flank_status"].startswith("placed") and r["final_start"] != "":
        d = max(abs(int(r["flank_start"]) - int(r["final_start"])), abs(int(r["flank_end"]) - int(r["final_end"])))
        r["flank_check"] = "agree(<=10bp)" if d <= 10 else f"differ({d}bp)"
    else:
        r["flank_check"] = "flank_lift_" + r["flank_status"].split("(")[0]

# ------------------------------------------------------------------ annotation
ann = {}
for hap in ("hap1", "hap2"):
    a = ann_paths(hap)
    fai = {l.split()[0]: int(l.split()[1]) for l in open(a["fai"])}
    rdna, cs, act = defaultdict(list), defaultdict(list), defaultdict(list)
    for l in open(a["censat"]):
        if l.startswith("track"):
            continue
        p = l.rstrip("\n").split("\t")
        c, s, e, n = p[0], int(p[1]), int(p[2]), p[3]
        (rdna if "rDNA" in n else cs)[c].append([s, e])
        if n.startswith("active_hor"):
            act[c].append(s)
    sd = defaultdict(list)
    for l in open(a["sd"]):
        if l.startswith(("track", "#")):
            continue
        p = l.split(); sd[p[0]].append([int(p[1]), int(p[2])])
    ann[hap] = dict(fai=fai, rdna=rdna, cs=cs, act={c: min(v) for c, v in act.items()}, sd=sd, rm_path=a["rm"])

windows = defaultdict(list)   # hap -> [(chrom, ws, we, gid)]
for gid, r in lift.items():
    if r["final_start"] == "" or r["final_end"] == "":
        continue
    hap = gaps[gid]["hap"]
    c = gaps[gid]["chrom"]
    clen = ann[hap]["fai"][c]
    s, e = int(r["final_start"]) - 1, int(r["final_end"])
    if e < s:
        s, e = e, s
    ws, we = max(0, s - WIN), min(clen, e + WIN)
    windows[hap].append((c, ws, we, gid))
    r["ctx_window"] = f"{final_name(hap, c)}:{ws + 1}-{we}"

rm_hits = defaultdict(list)
for hap, ws in windows.items():
    byc = defaultdict(list)
    for c, s, e, gid in ws:
        byc[c].append((s, e, gid))
    for l in open(ann[hap]["rm_path"]):
        p = l.split("\t", 3)
        c = p[0]
        if c not in byc:
            continue
        s, e = int(p[1]), int(p[2])
        for ws_, we_, gid in byc[c]:
            if s < we_ and e > ws_:
                rm_hits[gid].append([s, e])

for hap, ws in windows.items():
    A = ann[hap]
    for c, s, e, gid in ws:
        clen = A["fai"][c]
        win = [[s, e]]
        layers = OrderedDict()
        layers["rDNA"] = clip(A["rdna"].get(c, []), s, e)
        layers["CenSat"] = clip(A["cs"].get(c, []), s, e)
        layers["AcroPArm"] = clip([[0, A["act"][c]]] if c in ACRO and c in A["act"] else [], s, e)
        layers["SD"] = clip(A["sd"].get(c, []), s, e)
        layers["TeloSubtelo"] = clip([[0, min(500_000, clen)], [max(0, clen - 500_000), clen]], s, e)
        layers["OtherRepeat"] = clip(rm_hits.get(gid, []), s, e)
        rest, shares = win, OrderedDict()
        for k, iv in layers.items():
            part = merge([x for y in [iv] for x in y])
            take = [x for x in part]
            got = bp(clip(take, s, e))
            # exclusive: only what is still unassigned
            inter = []
            for a1, b1 in rest:
                for a2, b2 in take:
                    lo, hi = max(a1, a2), min(b1, b2)
                    if lo < hi:
                        inter.append([lo, hi])
            shares[k] = bp(inter)
            rest = subtract(rest, merge(take))
        shares["Unique"] = bp(rest)
        tot = e - s
        frac = OrderedDict((k, v / tot if tot else 0) for k, v in shares.items())
        cls = next((k for k in CLASSES if frac[k] >= THRESH), max(frac, key=frac.get))
        lift[gid]["context_class"] = cls
        for k in CLASSES:
            lift[gid][f"frac_{k}"] = round(frac[k], 3)
        lift[gid]["telo_dist"] = min(s, clen - e)

# ------------------------------------------------------------------ strategy
STRAT = {
    "R2": ("terminal end restored by local assembly",
           "R1: local hifiasm assembly of HiFi reads (opposite-haplotype template) placed at the open chromosome end "
           "with 100-N placeholders; R2: TGS-GapCloser with the same local assembly as donor"),
    "R3": ("unplaced scaffold", "R3: TGS-GapCloser, donor = same-haplotype RagTag unplaced scaffolds"),
    "R4": ("binned HiFi re-assembly (hifiasm)", "R4: TGS-GapCloser, donor = hifiasm assembly of parental-bin HiFi (QV50/Hamming0.05-filtered p_ctg)"),
    "R5": ("binned HiFi re-assembly (hifiasm)", "R5: TGS-GapCloser, donor = hifiasm assembly of parental + unclassified HiFi (QV50/Hamming0.05-filtered p_ctg)"),
    "R6": ("binned HiFi re-assembly (Flye)", "R6: TGS-GapCloser, donor = Flye assembly of parental-bin HiFi (QV50/Hamming0.05-filtered)"),
    "R7": ("binned HiFi re-assembly (Flye)", "R7: TGS-GapCloser, donor = Flye assembly of parental + unclassified HiFi (QV50/Hamming0.05-filtered)"),
    "R8tgs": ("contig chaining", "R8: single bridging contig chosen on the contig-to-contig alignment graph; filled by TGS-GapCloser with a custom PAF"),
    "R9": ("contig chaining", "R8: multi-contig chain (shortest path on the contig-to-contig alignment graph) inserted with 100-N placeholders; R9: placeholders closed by TGS-GapCloser with trio-binned HiFi reads"),
}
R8TGS_DONOR = {("hap1", "chr2"): "Flye_Binned_ONT contig_603 (Flye, binned ONT UL L50kb QV20; not QV-filtered)",
               ("hap1", "chr8"): "Flye_Binned_ONT contig_1389 (Flye, binned ONT UL L50kb QV20; not QV-filtered)",
               ("hap1", "chr7"): "Flye_Binned_HiFi_with0 contig_11070 (Flye, parental+unclassified HiFi; not QV-filtered)"}
CHAIN_DONOR = {("hap1", "chr22"): "Hifiasm_Binned_HiFi ptg007431l, Flye_Binned_HiFi contig_68, Hifiasm_Binned_HiFi ptg002546l, "
                                  "Hifiasm_Binned_HiFi ptg013936l(-), Hifiasm_Binned_ALT_HiFi_with0 atg006009l (unfiltered assemblies)",
               ("hap2", "chr3"): "Flye_Binned_HiFi_with0 contig_12809, contig_15768 (QV50/Hamming0.05-filtered)",
               ("hap2", "chr22"): "Flye_Binned_HiFi contig_2889, Hifiasm_Binned_HiFi_with0 ptg000806l(-), Flye_Binned_HiFi_with0 "
                                  "contig_4960, Hifiasm_Binned_HiFi_with0 ptg000045l (QV50/Hamming0.05-filtered)"}
LOCAL_DONOR = {("hap1", "chr13"): "6 local hifiasm contigs (ptg000021l, ptg000001l, ptg000049l(-), ptg000063l(-), ptg000081l, ptg000068c) of chr13_1_5000000 local assembly (triobin_p + unclassified HiFi)",
               ("hap2", "chr15"): "local hifiasm contig ptg000001l(-) 1-95,776 of chr15_94775221 local assembly (triobin_m + unclassified HiFi)"}

children = defaultdict(list)
for gid, g in gaps.items():
    if g["origin"] != "pre":
        for p in g["parent"].split(","):
            if p:
                children[p].append(gid)

HAPLAB = {"hap1": "paternal", "hap2": "maternal"}
ledger, internal = [], []
for gid, g in gaps.items():
    r = lift[gid]
    hap, c = g["hap"], g["chrom"]
    if g["origin"] == "pre":
        rnd = g["closed_in"]
        cls, det = STRAT[rnd]
        donor = R8TGS_DONOR.get((hap, c)) if rnd == "R8tgs" else CHAIN_DONOR.get((hap, c)) if rnd == "R9" else \
            LOCAL_DONOR.get((hap, c)) if rnd == "R2" else ""
        ch = children.get(gid, [])
        ledger.append(OrderedDict([
            ("gap_id", gid), ("haplotype", hap), ("parent_of_origin", HAPLAB[hap]), ("chrom", c),
            ("final_seq", r["final_chrom"]),
            ("pre_start", int(g["pre_start0"]) + 1), ("pre_end", g["pre_end"]), ("n_run_bp", g["n_len"]),
            ("gap_position", g["position"]),
            ("round_closed", "R8+R9" if rnd == "R9" else ("R8" if rnd == "R8tgs" else ("R1+R2" if rnd == "R2" else rnd))),
            ("round_n_run_disappeared", "R8" if rnd == "R8tgs" else rnd),
            ("close_mode", g["close_mode"]), ("tgs_gap_value_bp", g["tgs_value"]),
            ("strategy_class", cls), ("strategy_detail", det), ("donor", donor),
            ("gapclosed_start", r["gc_start"]), ("gapclosed_end", r["gc_end"]), ("filled_len_gapclosed", r["gc_len"]),
            ("final_start", r["final_start"]), ("final_end", r["final_end"]),
            ("filled_len_final", r["filled_len_final"]), ("lift_status", r["lift_status"]),
            ("flank_check", r["flank_check"]), ("flank_lift_status", r["flank_status"]),
            ("flank_final_start", r["flank_start"]), ("flank_final_end", r["flank_end"]),
            ("left_flank", r["L_status"]), ("right_flank", r["R_status"]),
            ("left_mapq", r["L_mapq"]), ("right_mapq", r["R_mapq"]), ("flank_bp", r["flank_bp"]),
            ("context_class", r.get("context_class", "")), ("context_window", r.get("ctx_window", "")),
        ] + [(f"frac_{k}", r.get(f"frac_{k}", "")) for k in CLASSES] + [
            ("internal_gaps", ",".join(ch)), ("n_internal_gaps", len(ch)), ("note", g["note"].strip())]))
    else:
        internal.append(OrderedDict([
            ("gap_id", gid), ("haplotype", hap), ("chrom", c), ("final_seq", r["final_chrom"]),
            ("type", "100-N placeholder (manual scaffolding)" if g["origin"].endswith("placeholder") else
             "N-run carried in by donor sequence"),
            ("created_in", g["created_in"]), ("closed_in", g["closed_in"]), ("close_mode", g["close_mode"]),
            ("tgs_gap_value_bp", g["tgs_value"]), ("n_run_bp", g["n_len"]), ("parent_gap", g["parent"]),
            ("filled_len_gapclosed", r["gc_len"]), ("final_start", r["final_start"]), ("final_end", r["final_end"]), ("filled_len_final", r["filled_len_final"]),
            ("lift_status", r["lift_status"]), ("context_class", r.get("context_class", "")), ("note", g["note"].strip())]))


def wtsv(p, rows):
    with open(p, "w") as fh:
        fh.write("\t".join(rows[0].keys()) + "\n")
        for x in rows:
            fh.write("\t".join(str(v) for v in x.values()) + "\n")


wtsv(f"{RES}/gap_ledger.tsv", ledger)
wtsv(f"{RES}/process_internal_gaps.tsv", internal)


def num(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return 0


def summarize(key, order=None):
    d = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for x in ledger:
        for h in (x["haplotype"], "diploid"):
            v = d[x[key]][h]
            v[0] += 1; v[1] += num(x["n_run_bp"]); v[2] += max(0, num(x["filled_len_final"]))
    rows = []
    keys = order or sorted(d)
    for k in keys:
        if k not in d:
            continue
        row = OrderedDict([(key, k)])
        for h in ("hap1", "hap2", "diploid"):
            row[f"{h}_gaps"], row[f"{h}_N_bp"], row[f"{h}_filled_bp_final"] = d[k][h]
        rows.append(row)
    tot = OrderedDict([(key, "TOTAL")])
    for h in ("hap1", "hap2", "diploid"):
        for i, nm in enumerate(("gaps", "N_bp", "filled_bp_final")):
            tot[f"{h}_{nm}"] = sum(r[f"{h}_{nm}"] for r in rows)
    rows.append(tot)
    return rows


SORDER = ["terminal end restored by local assembly", "unplaced scaffold", "binned HiFi re-assembly (hifiasm)",
          "binned HiFi re-assembly (Flye)", "contig chaining"]
wtsv(f"{RES}/summary_by_strategy.tsv", summarize("strategy_class", SORDER))
wtsv(f"{RES}/summary_by_context.tsv", summarize("context_class", CLASSES))
wtsv(f"{RES}/summary_by_round.tsv", summarize("round_closed", ["R1+R2", "R3", "R4", "R5", "R6", "R7", "R8", "R8+R9"]))
xt = []
for s in SORDER:
    for h in ("hap1", "hap2", "diploid"):
        row = OrderedDict([("strategy_class", s), ("haplotype", h)])
        for cl in CLASSES:
            sel = [x for x in ledger if x["strategy_class"] == s and x["context_class"] == cl and (h == "diploid" or x["haplotype"] == h)]
            row[f"{cl}_gaps"] = len(sel)
            row[f"{cl}_filled_bp"] = sum(max(0, num(x["filled_len_final"])) for x in sel)
        xt.append(row)
wtsv(f"{RES}/strategy_x_context.tsv", xt)
print("ledger rows", len(ledger), "internal", len(internal))
