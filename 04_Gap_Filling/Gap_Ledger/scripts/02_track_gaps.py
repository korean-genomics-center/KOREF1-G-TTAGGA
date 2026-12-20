#!/usr/bin/env python3
"""02_track_gaps.py - follow every N-run of the pre-gap-closing scaffold through the gap-closing lineage.

Lineage (from the --input_scaff / --scaff arguments in the seq_split.log files and the SGE job scripts):
  hap1: pre -> R1 manual -> R2 LocalASM -> R3 -> R4 -> R5 -> R6 -> R7 -> R8tgs (custom PAF) -> R8 manual -> R9 -> gap-closed
  hap2: pre -> R1 manual -> R2 LocalASM -> R3 -> R4 -> R5 -> R7 (input = R5 output) -> R8 manual -> R9 -> gap-closed
Side trials not in the lineage: Round2.Unplaced_Scaffolds (both), Round6.Flye_Hifi_Bin/Hap2, Round8.Hifiasm_Hifi_Bin_a and
Round8.Hifiasm_Hifi_Bin0_a (hap1). They are summarised (closed counts) but do not enter the ledger.

Gap identity is kept by order within each chromosome. Manual-scaffolding rounds (R1, R8) are replayed from their JSON
configs with the logic of 04_Gap_Filling/Manual_Scaffolding/run_manual_scaffolding_by_config.py: an 'assembly' element with
index i>0 is preceded by the original gap i-1; any other element is preceded by a new 100-N placeholder.
TGS-GapCloser rounds are read from <prefix>.orignial_scaff_infos (input layout) and <prefix>.updated_scaff_infos
(gap value after the round: ONT_FILL present = filled; value <= 0 without fill = contigs joined by overlap / abutment;
unchanged positive value = gap kept). Every step is checked against an independent N-run scan of the FASTA it produced.

Outputs (work/): gap_events.tsv (one row per gap and round event), gaps_tracked.tsv (one row per gap ever present),
side_trials.tsv, lineage_check.tsv,
gap_positions_by_step.tsv (0-based position of every open gap in the FASTA written by each step).
"""
import glob, json, os, sys
from pathlib import Path
from collections import defaultdict, OrderedDict

R = os.environ.get("KOREF_ROOT", "/path/to/KOREF")
G = f"{R}/Results/KOREF_Assembly/Gapfilling/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/TGS_Gapcloser_wo_Racon_wo_RawONT"
L = str(Path(__file__).resolve().parents[1])
NS = f"{L}/work/nscan"
W = f"{L}/work"

LINEAGE = {
    "hap1": [
        ("R1", "manual", f"{G}/Round1.Manual_Scaff/Hap1/scaffolding_config.json"),
        ("R2", "tgs", f"{G}/Round2.LocalASM/Hap1"),
        ("R3", "tgs", f"{G}/Round3.Unplaced_Scf/Hap1"),
        ("R4", "tgs", f"{G}/Round4.Hifiasm_Hifi_Bin/Hap1"),
        ("R5", "tgs", f"{G}/Round5.Hifiasm_Hifi_Bin0/Hap1"),
        ("R6", "tgs", f"{G}/Round6.Flye_Hifi_Bin/Hap1"),
        ("R7", "tgs", f"{G}/Round7.Flye_Hifi_Bin0/Hap1"),
        ("R8tgs", "tgs", f"{G}/Round8.Manual_Scaff/Hap1/TGSGapcloser_with_custom_paf"),
        ("R8", "manual", f"{G}/Round8.Manual_Scaff/Hap1/Manual_Scaffolding/scaffolding_config.json"),
        ("R9", "tgs", f"{G}/Round9.HiFi_trio/Hap1/Hap1.lrhqw5e0Pc"),
    ],
    "hap2": [
        ("R1", "manual", f"{G}/Round1.Manual_Scaff/Hap2/scaffolding_config.json"),
        ("R2", "tgs", f"{G}/Round2.LocalASM/Hap2"),
        ("R3", "tgs", f"{G}/Round3.Unplaced_Scf/Hap2"),
        ("R4", "tgs", f"{G}/Round4.Hifiasm_Hifi_Bin/Hap2"),
        ("R5", "tgs", f"{G}/Round5.Hifiasm_Hifi_Bin0/Hap2"),
        ("R7", "tgs", f"{G}/Round7.Flye_Hifi_Bin0/Hap2"),
        ("R8", "manual", f"{G}/Round8.Manual_Scaff/Hap2/scaffolding_config.json"),
        ("R9", "tgs", f"{G}/Round9.HiFi_trio/Hap2"),
    ],
}
SIDE = [
    ("hap1", "R2.Unplaced_Scaffolds(trial)", f"{G}/Round2.Unplaced_Scaffolds/Hap1"),
    ("hap2", "R2.Unplaced_Scaffolds(trial)", f"{G}/Round2.Unplaced_Scaffolds/Hap2"),
    ("hap2", "R6.Flye_Hifi_Bin(trial)", f"{G}/Round6.Flye_Hifi_Bin/Hap2"),
    ("hap1", "R8.Hifiasm_Hifi_Bin_a(trial)", f"{G}/Round8.Hifiasm_Hifi_Bin_a/Hap1"),
    ("hap1", "R8.Hifiasm_Hifi_Bin0_a(trial)", f"{G}/Round8.Hifiasm_Hifi_Bin0_a/Hap1"),
]


def read_nscan(tag):
    d = defaultdict(list)
    for l in open(f"{NS}/{tag}.nruns.bed"):
        c, s, e, n = l.split()
        d[c].append((int(s), int(e)))
    return d


def read_len(tag):
    return {l.split()[0]: int(l.split()[1]) for l in open(f"{NS}/{tag}.len.tsv")}


def read_tgs(d):
    f_orig = glob.glob(f"{d}/*.orignial_scaff_infos")
    assert len(f_orig) == 1, d
    pre = f_orig[0][: -len(".orignial_scaff_infos")]
    names = {l.split()[0]: l.split()[1] for l in open(pre + ".name_map")}

    def parse(path):
        sc = OrderedDict(); cur = None
        for l in open(path):
            l = l.rstrip("\n")
            if l.startswith(">"):
                cur = names[l.split()[1]]; sc[cur] = []
                continue
            p = l.split("\t")
            fill = None
            if len(p) > 7 and p[7].startswith("ONT_FILL="):
                fill = len(p[7]) - len("ONT_FILL=")
            # contig id, gap_after, contig_len, start(1-based), fill length
            sc[cur].append((p[0], int(p[2]), int(p[3]), int(p[4]), fill))
        return sc
    o, u = parse(pre + ".orignial_scaff_infos"), parse(pre + ".updated_scaff_infos")
    out = {}
    for c in o:
        rows = []
        for (cid, g, clen, st, _), (cid2, g2, clen2, st2, fill) in zip(o[c][:-1], u[c][:-1]):
            assert cid == cid2
            if fill is not None:
                status = "filled"
            elif g2 <= 0:
                status = "joined_overlap" if g2 < 0 else "joined_abut"
            else:
                assert g2 == g, (d, c, cid, g, g2)
                status = "kept"
            rows.append(dict(in_start0=st - 1 + clen, in_len=g, new_value=g2, fill_len=fill, status=status))
        assert o[c][-1][1] == 0
        out[c] = rows
    # output layout: S (kept sequence), N (gap kept), F (filled) segments, 1-based closed coordinates
    det = defaultdict(list); cur = None
    for l in open(pre + ".gap_fill_detail"):
        p = l.split()
        if not p:
            continue
        if p[0].startswith(">"):
            cur = p[0][1:]; continue
        det[cur].append((int(p[0]), int(p[1]), p[2]))
    for c, rows in out.items():
        segs = [s for s in det[c] if s[2] in "NF"]
        need = [r for r in rows if r["status"] in ("kept", "filled")]
        assert len(segs) == len(need), (d, c, len(segs), len(need))
        for r, s in zip(need, segs):
            assert (s[2] == "N") == (r["status"] == "kept"), (d, c)
            r["out_start0"], r["out_end"] = s[0] - 1, s[1]
    return out, pre


def main():
    events, gaps, checks, positions = [], OrderedDict(), [], []
    for hap, steps in LINEAGE.items():
        pre_n = read_nscan(f"{hap}.pre"); pre_len = read_len(f"{hap}.pre")
        cur = {}  # chr -> list of gap ids (in order)
        for c in pre_len:
            cur[c] = []
            for k, (s, e) in enumerate(pre_n.get(c, [])):
                gid = f"{hap}_{c}_g{k + 1:02d}"
                term = "p-terminal" if s <= 1000 else ("q-terminal" if pre_len[c] - e <= 1000 else "internal")
                gaps[gid] = dict(gap_id=gid, hap=hap, chrom=c, origin="pre", parent="", pre_start0=s, pre_end=e,
                                 n_len=e - s, position=term, created_in="", closed_in="", close_mode="",
                                 tgs_value="", fill_len_tgs="", r1_start0="", r1_end="", r1_n_len="", note="")
                cur[c].append(gid)
        prev_tag = "pre"
        for rnd, kind, path in steps:
            out_tag = rnd
            outn = read_nscan(f"{hap}.{out_tag}")
            if kind == "manual":
                cfg = json.load(open(path))["manual_scaffolding"]
                for c, elems in cfg.items():
                    old = cur[c]
                    if rnd == "R1":   # contig-end trims applied next to the original gaps
                        runs = pre_n.get(c, [])
                        bounds = [0] + [x for s, e in runs for x in (s, e)] + [pre_len[c]]
                        clens = [bounds[2 * i + 1] - bounds[2 * i] for i in range(len(runs) + 1)]
                        for el in elems:
                            if el["source"] != "assembly" or not el.get("range"):
                                continue
                            k = el["name_or_ind"]; a, b = el["range"]
                            if a > 1 and k >= 1:
                                gaps[old[k - 1]]["note"] += f"R1 trimmed {a - 1} bp from the right-flank contig; "
                            if b < clens[k] and k < len(old):
                                gaps[old[k]]["note"] += f"R1 trimmed {clens[k] - b} bp from the left-flank contig; "
                    new = []
                    used = set()
                    for i, el in enumerate(elems):
                        if i == 0:
                            continue
                        if el["source"] == "assembly":
                            gid = old[el["name_or_ind"] - 1]
                            new.append(gid); used.add(gid)
                        else:
                            prev = elems[i - 1]
                            # placeholder that takes the place of an unreferenced original gap right after the same
                            # assembly contig keeps that gap's identity (hap2 chr15 q-end)
                            if prev["source"] == "assembly" and prev["name_or_ind"] < len(old) and \
                                    old[prev["name_or_ind"]] not in [old[e2["name_or_ind"] - 1] for e2 in elems
                                                                   if e2["source"] == "assembly" and e2["name_or_ind"] > 0]:
                                gid = old[prev["name_or_ind"]]
                                new.append(gid); used.add(gid)
                                gaps[gid]["note"] += f"{rnd}: original N-run replaced by a 100-N placeholder at the same junction; "
                                continue
                            pid = f"{hap}_{c}_{rnd}p{sum(1 for x in gaps if x.startswith(f'{hap}_{c}_{rnd}p')) + 1:02d}"
                            gaps[pid] = dict(gap_id=pid, hap=hap, chrom=c, origin=f"{rnd}_placeholder", parent="",
                                             pre_start0="", pre_end="", n_len=100, position="internal",
                                             created_in=rnd, closed_in="", close_mode="", tgs_value="",
                                             fill_len_tgs="", r1_start0="", r1_end="", r1_n_len="",
                                             note=f"inserted next to {el['source']}:{el['name_or_ind']}; ")
                            new.append(pid)
                    for gid in old:
                        if gid not in used:
                            gaps[gid]["closed_in"] = rnd; gaps[gid]["close_mode"] = "removed_by_manual_scaffolding"
                            events.append(dict(hap=hap, round=rnd, gap_id=gid, chrom=c, in_len=gaps[gid]["n_len"],
                                               status="removed", new_value="", fill_len=""))
                    cur[c] = new
            else:
                tg, pre = read_tgs(path)
                for c in cur:
                    rows = tg.get(c, [])
                    assert len(rows) == len(cur[c]), (hap, rnd, c, len(rows), len(cur[c]))
                    keep = []  # (out_start0, gid)
                    fills = []  # (out_start0, out_end, gid)
                    for gid, r in zip(cur[c], rows):
                        events.append(dict(hap=hap, round=rnd, gap_id=gid, chrom=c, in_len=r["in_len"],
                                           status=r["status"], new_value=r["new_value"],
                                           fill_len="" if r["fill_len"] is None else r["fill_len"]))
                        if r["status"] == "kept":
                            keep.append((r["out_start0"], gid))
                        else:
                            gaps[gid]["closed_in"] = rnd; gaps[gid]["close_mode"] = r["status"]
                            gaps[gid]["tgs_value"] = r["new_value"]
                            gaps[gid]["fill_len_tgs"] = "" if r["fill_len"] is None else r["fill_len"]
                            if r["status"] == "filled":
                                fills.append((r["out_start0"], r["out_end"], gid))
                    # N-runs carried in with the donor sequence of a fill (e.g. ntLink 20-N gaps inside an
                    # unplaced scaffold) become new gaps of the next round
                    kept_pos = {s for s, _ in keep}
                    for s, e in outn.get(c, []):
                        if s in kept_pos:
                            continue
                        host = [f for f in fills if f[0] <= s and e <= f[1]]
                        assert len(host) == 1, (hap, rnd, c, s, e)
                        par = host[0][2]
                        pid = f"{hap}_{c}_{rnd}d{sum(1 for x in gaps if x.startswith(f'{hap}_{c}_{rnd}d')) + 1:02d}"
                        gaps[pid] = dict(gap_id=pid, hap=hap, chrom=c, origin=f"{rnd}_donor_N", parent=par,
                                         pre_start0="", pre_end="", n_len=e - s, position="internal",
                                         created_in=rnd, closed_in="", close_mode="", tgs_value="",
                                         fill_len_tgs="", r1_start0="", r1_end="", r1_n_len="",
                                         note=f"N-run inside the {rnd} fill of {par} (donor sequence carried an N-run); ")
                        gaps[par]["note"] += f"{rnd} fill carried a {e - s}-bp N-run ({pid}); "
                        keep.append((s, pid))
                    cur[c] = [g for _, g in sorted(keep)]
            # check against the N-run scan of the output of this step
            ok = True
            for c in cur:
                exp = [gaps[g]["n_len"] for g in cur[c]]
                obs = [e - s for s, e in outn.get(c, [])]
                if obs != exp:
                    ok = False
                    print("MISMATCH", hap, rnd, c, obs, exp, file=sys.stderr)
                for g, (s, e) in zip(cur[c], outn.get(c, [])):
                    positions.append(dict(hap=hap, step=rnd, gap_id=g, chrom=c, start0=s, end=e, n_len=e - s))
                if rnd == "R1":
                    for g, (s, e) in zip(cur[c], outn.get(c, [])):
                        gaps[g]["r1_start0"], gaps[g]["r1_end"], gaps[g]["r1_n_len"] = s, e, e - s
            n_cur = sum(len(v) for v in cur.values())
            n_obs = sum(len(v) for v in outn.values())
            checks.append(dict(hap=hap, step=rnd, gaps_tracked_after=n_cur, nruns_in_output_fasta=n_obs,
                               nbp_in_output_fasta=sum(e - s for v in outn.values() for s, e in v),
                               consistent=ok and n_cur == n_obs))
            prev_tag = out_tag
        assert sum(len(v) for v in cur.values()) == 0, (hap, cur)

    # parents of placeholders: the original gap whose span they sit in (same chromosome, same manual round)
    for gid, g in gaps.items():
        if g["origin"].endswith("placeholder"):
            c, hap, rnd = g["chrom"], g["hap"], g["created_in"]
            cands = [x for x in gaps.values() if x["hap"] == hap and x["chrom"] == c and x["origin"] == "pre"
                     and x["closed_in"] in (("R2",) if rnd == "R1" else ("R9",))]
            g["parent"] = ",".join(x["gap_id"] for x in cands)

    def wtsv(path, rows):
        with open(path, "w") as fh:
            keys = list(rows[0].keys())
            fh.write("\t".join(keys) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    wtsv(f"{W}/gap_events.tsv", events)
    wtsv(f"{W}/gaps_tracked.tsv", list(gaps.values()))
    wtsv(f"{W}/lineage_check.tsv", checks)
    wtsv(f"{W}/gap_positions_by_step.tsv", positions)
    side = []
    for hap, lab, d in SIDE:
        tg, pre = read_tgs(d)
        cnt = defaultdict(int)
        for c, rows in tg.items():
            for r in rows:
                cnt[r["status"]] += 1
        side.append(dict(hap=hap, trial=lab, gaps_in=sum(cnt.values()), filled=cnt["filled"],
                         joined=cnt["joined_overlap"] + cnt["joined_abut"], kept=cnt["kept"],
                         used_downstream="no", prefix=os.path.basename(pre)))
    wtsv(f"{W}/side_trials.tsv", side)
    print(open(f"{W}/lineage_check.tsv").read())


if __name__ == "__main__":
    main()
