#!/usr/bin/env python3
"""Per-array evaluation of Bionano consensus-map support for KOREF1 rDNA arrays.

Inputs (joint diploid alignment from 01_diploid_cmap_and_align.sh):
  work/diploid_cmap/diploid_NTBSPQI_0kb_0labels.cmap (+ _key.txt)
  work/align_irys_default/alignref/Molecules_Assembled.xmap     (primary; Solve Irys characterizeDefault)
  work/align_irys_multimatch/alignref/Molecules_Assembled.xmap  (same + -MultiMatches 5; secondary placements)
  Resources/BioNano/Molecules_Assembled.cmap (query consensus maps)
  CenSat BEDs (hap1, hap2)

Outputs (results/tables):
  rdna_arrays.tsv                 canonical arrays re-derived from CenSat (merged rDNA rows >= 50 kb, chr13/14/15/21/22)
  rdna_array_alignments.tsv       every alignment (conf >= threshold) overlapping an array or its 500 kb flanks
  rdna_array_summary.tsv          one row per array: distinct maps, flank anchoring, spanning verdict, lower bounds
  rdna_map_placements.tsv         all placements (primary + multimatch) of maps touching arrays (haplotype ambiguity)
  rdna_label_periodicity.tsv      Nt.BspQI label density / unit periodicity inside arrays vs flanks
  summary.json
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation")
R = Path("/path/to/KOREF")
CENSAT = {
    "hap1": R / "Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap1/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta.rm.cenSat.bed",
    "hap2": R / "Results/KOREF_Assembly/Repeat_Annotation/Centromere_Annotation/AlphaAnnotation/Hap2/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta.rm.cenSat.bed",
}
QUERY_CMAP = R / "Resources/BioNano/Molecules_Assembled.cmap"
ACRO = ("chr13", "chr14", "chr15", "chr21", "chr22")
HAPLABEL = {"hap1": "pat", "hap2": "mat"}
UNIT_BP = 44838          # KY962518.1 45S unit
FLANK_WIN = 500_000      # window around arrays used to collect alignments


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--min-conf", type=float, default=12.0,
                    help="XMAP confidence threshold (Solve characterizeDefault -T 1e-12 => -log10 P >= 12)")
    ap.add_argument("--anchor-bp", type=int, default=20_000, help="min aligned bp into a flank to call it anchored")
    ap.add_argument("--anchor-labels", type=int, default=3, help="min matched labels inside a flank to call it anchored")
    return ap.parse_args()


def read_cmap(path):
    """Return {id: (length, [label positions])} for channel-1 labels."""
    maps = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            mid, ln, ch, pos = p[0], float(p[1]), p[4], float(p[5])
            m = maps.setdefault(mid, [ln, []])
            if ch == "1":
                m[1].append(pos)
    return maps


def read_key(path):
    key = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("CompntId"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                key[p[0]] = p[1]
    return key


def contig_to_hap(name):
    if name.endswith("_Hap1"):
        return "hap1", name[:-5]
    if name.endswith("_Hap2"):
        return "hap2", name[:-5]
    return {"chrY": "hap1", "chrX": "hap2"}.get(name, "NA"), name


def read_xmap(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            rows.append({
                "entry": p[0], "qry": p[1], "ref": p[2],
                "qs": float(p[3]), "qe": float(p[4]), "rs": float(p[5]), "re": float(p[6]),
                "ori": p[7], "conf": float(p[8]), "qlen": float(p[10]), "rlen": float(p[11]),
                "pairs": [(int(a), int(b)) for a, b in re.findall(r"\((\d+),(\d+)\)", p[13])],
            })
    return rows


def read_censat(path):
    rows = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("track") or not line.strip():
                continue
            p = line.split("\t")
            rows[p[0]].append((int(p[1]), int(p[2]), p[3]))
    for c in rows:
        rows[c].sort()
    return rows


def derive_arrays(censat):
    arrays = []
    for hap, rows in censat.items():
        for chrom in ACRO:
            iv = [(s, e) for s, e, lab in rows.get(chrom, []) if lab == "rDNA"]
            merged = []
            for s, e in iv:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            for s, e in merged:
                if e - s >= 50_000:
                    arrays.append({"array_id": f"{hap}__{chrom}_{s}_{e}", "hap": hap, "parent": HAPLABEL[hap],
                                   "chrom": chrom, "start": s, "end": e, "length": e - s})
    return arrays


def flank_composition(censat_rows, s, e):
    """bp of [s,e) annotated as satellite (non-'ct', non-rDNA), 'ct', rDNA."""
    sat = ct = rdna = 0
    for a, b, lab in censat_rows:
        if b <= s or a >= e:
            continue
        ov = min(b, e) - max(a, s)
        if lab == "rDNA":
            rdna += ov
        elif lab == "ct":
            ct += ov
        else:
            sat += ov
    return sat, ct, rdna


def period_fraction(pos, lo=UNIT_BP - 1500, hi=UNIT_BP + 1500):
    """Fraction of labels having another label at +lo..+hi (one 45S unit downstream)."""
    if len(pos) < 2:
        return float("nan")
    pos = sorted(pos)
    hit = n = 0
    for x in pos:
        if x + hi > pos[-1]:
            break
        n += 1
        j = bisect.bisect_left(pos, x + lo)
        if j < len(pos) and pos[j] <= x + hi:
            hit += 1
    return hit / n if n else float("nan")


def collapse(pos, res=1500):
    """Merge labels closer than `res` bp (approximate optical resolution)."""
    out = []
    for x in sorted(pos):
        if out and x - out[-1] < res:
            continue
        out.append(x)
    return out


def main():
    a = parse_args()
    W = D / "work"
    out = D / "results/tables"
    out.mkdir(parents=True, exist_ok=True)
    refmaps = read_cmap(W / "diploid_cmap/diploid_NTBSPQI_0kb_0labels.cmap")
    key = read_key(W / "diploid_cmap/diploid_NTBSPQI_0kb_0labels_key.txt")
    qmaps = read_cmap(QUERY_CMAP)
    censat = {h: read_censat(p) for h, p in CENSAT.items()}
    arrays = derive_arrays(censat)

    # NB: RefAligner merges closely spaced labels on input, so XMAP site IDs refer to the
    # alignref/*_r.cmap and *_q.cmap written by the run, not to the raw in-silico / input CMAPs.
    aln_ref = read_cmap(W / "align_irys_default/alignref/Molecules_Assembled_r.cmap")
    aln_qry = read_cmap(W / "align_irys_default/alignref/Molecules_Assembled_q.cmap")
    runs = {}
    for run in ("irys_default", "irys_multimatch"):
        xr = read_xmap(W / f"align_{run}/alignref/Molecules_Assembled.xmap")
        for r in xr:
            r["hap"], r["chrom"] = contig_to_hap(key[r["ref"]])
            r["contig"] = key[r["ref"]]
            r["run"] = run
        runs[run] = xr

    # ---------------- per alignment metrics (run A = primary; run B = with secondary placements)
    by_qry = {run: defaultdict(list) for run in runs}
    for run, xr in runs.items():
        for r in xr:
            by_qry[run][r["qry"]].append(r)

    def eval_run(run):
        out_rows = []
        for arr in arrays:
            rpos = aln_ref[[k for k, v in key.items() if v == (arr["chrom"] + ("_Hap1" if arr["hap"] == "hap1" else "_Hap2"))][0]][1]
            for r in runs[run]:
                if r["hap"] != arr["hap"] or r["chrom"] != arr["chrom"] or r["conf"] < a.min_conf:
                    continue
                if r["re"] < arr["start"] - FLANK_WIN or r["rs"] > arr["end"] + FLANK_WIN:
                    continue
                qpos = aln_qry[r["qry"]][1]
                pr = [(rpos[i - 1], qpos[j - 1]) for i, j in r["pairs"]]
                ref_lab = [x for x, _ in pr]
                in_arr = sum(arr["start"] <= x < arr["end"] for x in ref_lab)
                d_lab = sum(x < arr["start"] for x in ref_lab)
                p_lab = sum(x >= arr["end"] for x in ref_lab)
                overlap = max(0, min(r["re"], arr["end"]) - max(r["rs"], arr["start"]))
                d_bp = max(0, min(r["re"], arr["start"]) - r["rs"]) if r["rs"] < arr["start"] else 0
                p_bp = max(0, r["re"] - max(r["rs"], arr["end"])) if r["re"] > arr["end"] else 0
                # unaligned query overhangs expressed in reference direction
                if r["ori"] == "+":
                    over_lo, over_hi = r["qs"], r["qlen"] - r["qe"]
                else:
                    over_lo, over_hi = r["qlen"] - r["qs"], r["qe"]
                d_anch = d_bp >= a.anchor_bp and d_lab >= a.anchor_labels
                p_anch = p_bp >= a.anchor_bp and p_lab >= a.anchor_labels
                row = {
                    "run": run, "array_id": arr["array_id"], "parent": arr["parent"], "contig": r["contig"],
                    "map_id": r["qry"], "xmap_entry": r["entry"], "orientation": r["ori"], "confidence": r["conf"],
                    "ref_start": int(r["rs"]), "ref_end": int(r["re"]), "aligned_ref_bp": int(r["re"] - r["rs"]),
                    "qry_start": int(r["qs"]), "qry_end": int(r["qe"]),
                    "map_len_bp": int(r["qlen"]), "matched_labels": len(r["pairs"]),
                    "array_overlap_bp": int(overlap), "labels_in_array": in_arr,
                    "distal_flank_bp": int(d_bp), "distal_flank_labels": d_lab,
                    "proximal_flank_bp": int(p_bp), "proximal_flank_labels": p_lab,
                    "distal_anchored": d_anch, "proximal_anchored": p_anch,
                    "spans_array": d_anch and p_anch and overlap == arr["length"],
                    "unaligned_overhang_toward_lower_bp": int(over_lo), "unaligned_overhang_toward_higher_bp": int(over_hi),
                }
                # size concordance across the array for spanning alignments:
                # last matched label before the array vs first matched label after it
                sz = {"anchor_ref_dist_bp": "", "anchor_qry_dist_bp": "",
                      "implied_array_len_bp": "", "implied_minus_assembled_bp": ""}
                if row["spans_array"]:
                    da = max(t for t in pr if t[0] < arr["start"])
                    pa = min(t for t in pr if t[0] >= arr["end"])
                    rd, qd = pa[0] - da[0], abs(pa[1] - da[1])
                    # unscaled: Irys consensus-map sizing error is ~1%, far below the indels seen here
                    sz = {"anchor_ref_dist_bp": int(rd), "anchor_qry_dist_bp": int(qd),
                          "implied_array_len_bp": int(arr["length"] + qd - rd),
                          "implied_minus_assembled_bp": int(qd - rd)}
                # largest discordance between consecutive matched label intervals (map minus reference)
                dif = [abs(pr[i + 1][1] - pr[i][1]) - (pr[i + 1][0] - pr[i][0]) for i in range(len(pr) - 1)]
                big = max(dif, key=abs) if dif else 0
                sz["largest_interval_discordance_bp"] = int(big)
                sz["n_interval_discordances_gt10kb"] = sum(abs(x) > 10_000 for x in dif)
                row.update(sz)
                # other local alignments (same run, conf >= thr) of the same query segment elsewhere
                ql, qh = min(r["qs"], r["qe"]), max(r["qs"], r["qe"])
                conflicts = []
                for o in by_qry[run].get(r["qry"], []):
                    if o is r or o["conf"] < a.min_conf:
                        continue
                    ol, oh = min(o["qs"], o["qe"]), max(o["qs"], o["qe"])
                    ov = min(qh, oh) - max(ql, ol)
                    if ov > 0.25 * (qh - ql):
                        conflicts.append(f"{o['contig']}:{int(o['rs'])}-{int(o['re'])}({o['conf']})")
                row["same_query_segment_also_aligned_to"] = ";".join(conflicts)
                # one-sided anchored maps ending inside the array -> lower bound of array length
                lb_aln = lb_ext = None
                if overlap > 0 and d_anch and not p_anch and r["re"] < arr["end"]:
                    lb_aln, lb_ext, ov_side, toward_hi = overlap, overlap + over_hi, over_hi, True
                elif overlap > 0 and p_anch and not d_anch and r["rs"] > arr["start"]:
                    lb_aln, lb_ext, ov_side, toward_hi = overlap, overlap + over_lo, over_lo, False
                row["lower_bound_aligned_bp"] = lb_aln if lb_aln is not None else ""
                row["lower_bound_with_overhang_bp"] = int(lb_ext) if lb_ext is not None else ""
                # rDNA-like periodicity of query labels in the overhang that points into the array
                per = ""
                if lb_aln is not None and ov_side > UNIT_BP * 2:
                    ql, qh = (min(r["qs"], r["qe"]), max(r["qs"], r["qe"]))
                    if (r["ori"] == "+") == toward_hi:
                        ovl = [x for x in qpos if x > qh]
                    else:
                        ovl = [x for x in qpos if x < ql]
                    per = round(period_fraction(collapse(ovl)), 3)
                row["overhang_unit_periodicity"] = per
                out_rows.append(row)
        return out_rows

    aln_rows = eval_run("irys_default")
    aln_rows_mm = eval_run("irys_multimatch")
    by_array = defaultdict(list)
    for row in aln_rows:
        by_array[row["array_id"]].append(row)

    # ---------------- placements of all maps touching arrays (primary + multimatch)
    touching = {r["map_id"] for r in aln_rows if r["array_overlap_bp"] > 0}
    place_rows = []
    for run, xr in runs.items():
        for r in xr:
            if r["qry"] in touching:
                place_rows.append({"map_id": r["qry"], "run": run, "contig": r["contig"], "parent": HAPLABEL.get(r["hap"], "NA"),
                                   "ref_start": int(r["rs"]), "ref_end": int(r["re"]), "orientation": r["ori"],
                                   "confidence": r["conf"], "matched_labels": len(r["pairs"]),
                                   "map_len_bp": int(r["qlen"]), "passes_threshold": r["conf"] >= a.min_conf})
    place_rows.sort(key=lambda x: (int(x["map_id"]), x["run"], -x["confidence"]))

    # ---------------- per array summary
    summ = []
    for arr in arrays:
        rows = by_array.get(arr["array_id"], [])
        ov = [r for r in rows if r["array_overlap_bp"] > 0]
        maps = sorted({r["map_id"] for r in ov}, key=int)
        # union coverage of array by alignments
        iv = sorted((max(r["ref_start"], arr["start"]), min(r["ref_end"], arr["end"])) for r in ov)
        cov = 0; cur = None
        for s, e in iv:
            if cur is None or s > cur[1]:
                if cur: cov += cur[1] - cur[0]
                cur = [s, e]
            else:
                cur[1] = max(cur[1], e)
        if cur: cov += cur[1] - cur[0]
        best = max(ov, key=lambda r: r["array_overlap_bp"]) if ov else None
        lbs = [r["lower_bound_aligned_bp"] for r in ov if r["lower_bound_aligned_bp"] != ""]
        lbx = [r["lower_bound_with_overhang_bp"] for r in ov if r["lower_bound_with_overhang_bp"] != ""]
        crow = censat[arr["hap"]][arr["chrom"]]
        dsat, dct, _ = flank_composition(crow, arr["start"] - 100_000, arr["start"])
        psat, pct, _ = flank_composition(crow, arr["end"], arr["end"] + 100_000)
        summ.append({
            "array_id": arr["array_id"], "parent": arr["parent"], "chrom": arr["chrom"],
            "array_start": arr["start"], "array_end": arr["end"], "array_len_bp": arr["length"],
            "n_maps_overlapping": len(maps), "map_ids": ",".join(maps),
            "map_conf": ",".join(f"{r['map_id']}:{r['confidence']}" for r in sorted(ov, key=lambda r: int(r["map_id"]))),
            "union_cov_bp": cov, "union_cov_frac": round(cov / arr["length"], 3),
            "best_single_map": best["map_id"] if best else "", "best_single_overlap_bp": best["array_overlap_bp"] if best else 0,
            "best_single_frac": round(best["array_overlap_bp"] / arr["length"], 3) if best else 0,
            "max_distal_flank_bp": max([r["distal_flank_bp"] for r in ov], default=0),
            "max_proximal_flank_bp": max([r["proximal_flank_bp"] for r in ov], default=0),
            "n_distal_anchored": sum(r["distal_anchored"] for r in ov),
            "n_proximal_anchored": sum(r["proximal_anchored"] for r in ov),
            "any_single_map_spans": any(r["spans_array"] for r in ov),
            "any_map_touches_both_flanks": any(r["distal_flank_bp"] > 0 and r["proximal_flank_bp"] > 0 for r in ov),
            "secondary_only_maps": ",".join(sorted({r["map_id"] for r in aln_rows_mm if r["array_id"] == arr["array_id"]
                                                    and r["array_overlap_bp"] > 0} - set(maps), key=int)),
            "max_lower_bound_aligned_bp": max(lbs, default=""),
            "max_lower_bound_with_overhang_bp": max(lbx, default=""),
            "distal100kb_sat_bp": dsat, "distal100kb_ct_bp": dct,
            "proximal100kb_sat_bp": psat, "proximal100kb_ct_bp": pct,
        })

    # ---------------- label periodicity (in-silico reference)
    per_rows = []
    for arr in arrays:
        cname = arr["chrom"] + ("_Hap1" if arr["hap"] == "hap1" else "_Hap2")
        rid = [k for k, v in key.items() if v == cname][0]
        pos = refmaps[rid][1]
        for reg, s, e in (("array", arr["start"], arr["end"]),
                          ("distal_200kb", arr["start"] - 200_000, arr["start"]),
                          ("proximal_200kb", arr["end"], arr["end"] + 200_000)):
            lab = [x for x in pos if s <= x < e]
            col = collapse(lab)
            iv = [col[i + 1] - col[i] for i in range(len(col) - 1)]
            per_rows.append({"array_id": arr["array_id"], "region": reg, "bp": e - s, "n_labels": len(lab),
                             "labels_per_100kb": round(len(lab) / (e - s) * 1e5, 2),
                             "n_resolved_labels_1.5kb": len(col),
                             "max_interval_bp": max(iv, default=0),
                             "frac_labels_with_partner_at_1unit": round(period_fraction(col), 3)})

    # ---------------- unit-offset ambiguity: same map, same reference interval, query offset shifted
    offs = []
    grp = defaultdict(list)
    for r in aln_rows_mm:
        if r["array_overlap_bp"] > 0:
            grp[(r["array_id"], r["map_id"], r["ref_start"], r["ref_end"])].append(r)
    for (aid, mid, rs, re_), g in sorted(grp.items()):
        if len(g) < 2:
            continue
        qs = sorted(min(x["qry_start"], x["qry_end"]) for x in g)
        steps = [qs[i + 1] - qs[i] for i in range(len(qs) - 1)]
        confs = [x["confidence"] for x in g]
        offs.append({"array_id": aid, "map_id": mid, "ref_start": rs, "ref_end": re_, "n_alternative_offsets": len(g),
                     "query_offset_steps_bp": ",".join(str(x) for x in steps),
                     "conf_min": min(confs), "conf_max": max(confs)})
    def wtsv(path, rows):
        if not rows:
            path.write_text("")
            return
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)

    wtsv(out / "rdna_arrays.tsv", arrays)
    wtsv(out / "rdna_array_alignments.tsv", aln_rows)
    wtsv(out / "rdna_array_alignments_with_secondary.tsv", aln_rows_mm)
    wtsv(out / "rdna_array_summary.tsv", summ)
    wtsv(out / "rdna_map_placements.tsv", place_rows)
    wtsv(out / "rdna_label_periodicity.tsv", per_rows)
    wtsv(out / "rdna_unit_offset_ambiguity.tsv", offs)

    # genome-wide stats of the joint alignment
    def gstats(xr):
        ok = [r for r in xr if r["conf"] >= a.min_conf]
        qs = {r["qry"] for r in ok}
        return {"n_records": len(xr), "n_records_conf_ge_thr": len(ok), "n_maps_aligned_conf_ge_thr": len(qs),
                "n_query_maps": len(qmaps), "frac_maps_aligned": round(len(qs) / len(qmaps), 4),
                "n_maps_hap1_only": len({r["qry"] for r in ok if r["hap"] == "hap1"} - {r["qry"] for r in ok if r["hap"] == "hap2"}),
                "n_maps_hap2_only": len({r["qry"] for r in ok if r["hap"] == "hap2"} - {r["qry"] for r in ok if r["hap"] == "hap1"}),
                "n_maps_both_haps": len({r["qry"] for r in ok if r["hap"] == "hap1"} & {r["qry"] for r in ok if r["hap"] == "hap2"})}
    js = {"min_conf": a.min_conf, "anchor_bp": a.anchor_bp, "anchor_labels": a.anchor_labels,
          "runs": {k: gstats(v) for k, v in runs.items()},
          "n_arrays": len(arrays),
          "n_arrays_with_spanning_map": sum(s["any_single_map_spans"] for s in summ),
          "n_arrays_any_map_touching_both_flanks": sum(s["any_map_touches_both_flanks"] for s in summ),
          "n_offset_ambiguous_groups": len(offs),
          "offset_steps_within_unit_pm3kb": sum(1 for o in offs for x in o["query_offset_steps_bp"].split(",") if abs(int(x) - UNIT_BP) <= 3000),
          "offset_steps_total": sum(len(o["query_offset_steps_bp"].split(",")) for o in offs),
          "arrays_spanned_by_any_placement_incl_secondary": sorted({r["array_id"] for r in aln_rows_mm if r["spans_array"]})}
    (out / "summary.json").write_text(json.dumps(js, indent=2))
    print(json.dumps(js, indent=2))


if __name__ == "__main__":
    main()
