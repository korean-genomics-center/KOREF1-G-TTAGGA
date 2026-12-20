#!/usr/bin/env python3
"""32 / KI_P_LC3: Bionano (Nt.BspQI) single-molecule and consensus-map support of chr15_Hap1:0-2,395,397
(paternal chr15 distal p-arm), with the same metrics on the other 9 acrocentric distal p-arms.

Inputs (read-only, analysis 26):
  work/molecules/aln/molecules.xmap + molecules_r.cmap  342,348 deduplicated single-molecule maps aligned once to the
      in-silico diploid Nt.BspQI CMAP (RefAligner alignmolvref, Irys preset, -T 1e-9, -MultiMatches 10)
  results/alignments/consensus_to_diploid.irys_{default,multimatch}.xmap  3,286 consensus maps (joint diploid alignment)
  results/tables/rdna_arrays.tsv, rdna_molecule_alignments.tsv
Classes (as in 26/06): best (top confidence, ties kept); chrU = best and no alignment on another chromosome within
delta = 3 log10; hapU = best and no alignment at any other locus (incl. the homologue) within delta.
Crossing a point p: >= 3 matched labels and >= 20 kb on each side of p in one alignment (strict: >= 5 labels, >= 50 kb).
Outputs: results/tables/bionano_lc3_*.tsv, bionano_lc3_summary.json
"""
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

P1 = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses")
B = P1 / "26_OpticalMap_rDNA_Revalidation"
D = P1 / "32_OpticalMap_LC3_chr15"
T = D / "results/tables"
ACRO = [f"chr{c}_Hap{h}" for c in (13, 14, 15, 21, 22) for h in (1, 2)]
LC3 = ("chr15_Hap1", 0, 2_395_397)
DELTA = 3.0
MINCONF = 9.0


def read_key(path):
    key = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("CompntId"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            key[p[0]] = p[1]
    return key


def read_ref_labels(path, keep_ids):
    out = defaultdict(list)
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.split("\t", 6)
        if p[0] in keep_ids and p[4] == "1":
            out[p[0]].append(float(p[5]))
    return {k: np.array(v) for k, v in out.items()}


def parse_xmap(path, mol_filter=None):
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if mol_filter is not None and p[1] not in mol_filter:
            continue
        yield {"qry": p[1], "ref": p[2], "qs": float(p[3]), "qe": float(p[4]), "rs": float(p[5]), "re": float(p[6]),
               "ori": p[7], "conf": float(p[8]), "qlen": float(p[10]), "aln": p[13]}


def chrom_of(c):
    return c.split("_")[0]


def main():
    key = read_key(B / "results/alignments/diploid_NTBSPQI_0kb_0labels_key.txt")
    cid = {v: k for k, v in key.items()}
    acro_ids = {cid[c] for c in ACRO}
    a0 = {}
    for a in csv.DictReader(open(B / "results/tables/rdna_arrays.tsv"), delimiter="\t"):
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        a0[c] = min(a0.get(c, 10**12), int(a["start"]))
    rlab = read_ref_labels(B / "work/molecules/aln/molecules_r.cmap", acro_ids)

    xm = B / "work/molecules/aln/molecules.xmap"
    # pass 1: molecules with any confident alignment touching a distal p-arm window (0 .. first array start + 300 kb)
    touch = set()
    for r in parse_xmap(xm):
        if r["conf"] >= MINCONF and r["ref"] in acro_ids and r["rs"] < a0[key[r["ref"]]] + 300_000:
            touch.add(r["qry"])
    # pass 2: all confident records of those molecules (for placement classes)
    by_mol = defaultdict(list)
    for r in parse_xmap(xm, touch):
        if r["conf"] >= MINCONF:
            r["contig"] = key[r["ref"]]
            by_mol[r["qry"]].append(r)
    recs = []
    for m, rs in by_mol.items():
        best = max(x["conf"] for x in rs)
        for r in rs:
            r["is_best"] = r["conf"] >= best - 1e-6
            others = [o for o in rs if o is not r and not (o["contig"] == r["contig"] and
                      min(o["re"], r["re"]) - max(o["rs"], r["rs"]) > 0.5 * min(o["re"] - o["rs"], r["re"] - r["rs"]))]
            r["chrU"] = r["is_best"] and not any(o["conf"] >= r["conf"] - DELTA for o in others if chrom_of(o["contig"]) != chrom_of(r["contig"]))
            r["hapU"] = r["is_best"] and not any(o["conf"] >= r["conf"] - DELTA for o in others)
            r["n_tied_best"] = sum(1 for o in rs if o["conf"] >= best - 1e-6)
            r["best_alt"] = max(others, key=lambda o: o["conf"]) if others else None
            if r["ref"] in acro_ids and r["is_best"]:
                idx = [int(a) for a, b in re.findall(r"\((\d+),(\d+)\)", r["aln"])]
                r["sites"] = np.sort(rlab[r["ref"]][np.array(idx) - 1]) if idx else np.array([])
                recs.append(r)

    def cross_ok(st, pos, bp, n):
        l, rr = st[st < pos], st[st > pos]
        return len(l) >= n and len(rr) >= n and pos - l.min() >= bp and rr.max() - pos >= bp

    def crossing(contig, pos, bp=20_000, n=3):
        k = {"best": 0.0, "best_n": 0, "chrU": 0, "hapU": 0}
        for r in recs:
            if r["contig"] == contig and r["rs"] < pos < r["re"] and cross_ok(r["sites"], pos, bp, n):
                k["best"] += 1.0 / r["n_tied_best"]
                k["best_n"] += 1
                k["chrU"] += r["chrU"]
                k["hapU"] += r["hapU"]
        return k

    def nlab(contig, lo, hi):
        x = rlab[cid[contig]]
        return int(((x > lo) & (x < hi)).sum())

    # ---- per-point crossing profile along every distal p-arm (offsets measured from the first array start = DJ)
    rows = []
    for c in ACRO:
        pts = sorted(set(list(range(100_000, a0[c] - 50_000 + 1, 50_000)) + [a0[c] - off for off in (300_000, 200_000, 150_000, 100_000, 50_000, 25_000)] + [a0[c]]))
        for p in pts:
            k = crossing(c, p)
            k5 = crossing(c, p, 50_000, 5)
            rows.append({"contig": c, "pos": p, "offset_from_DJ_bp": p - a0[c], "is_DJ_boundary": p == a0[c],
                         "ref_labels_pos-100kb_pos": nlab(c, p - 100_000, p), "ref_labels_pos_pos+100kb": nlab(c, p, p + 100_000),
                         "crossing_best_weighted": round(k["best"], 2), "crossing_best_n": k["best_n"],
                         "crossing_chrU": k["chrU"], "crossing_hapU": k["hapU"],
                         "crossing_best_n_50kb5": k5["best_n"], "crossing_chrU_50kb5": k5["chrU"], "crossing_hapU_50kb5": k5["hapU"]})
    with open(T / "bionano_lc3_crossing_profile.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

    # ---- per-arm summary
    arm = []
    for c in ACRO:
        rr = [x for x in rows if x["contig"] == c and not x["is_DJ_boundary"] and x["offset_from_DJ_bp"] <= -50_000]
        dj = [x for x in rows if x["contig"] == c and x["is_DJ_boundary"]][0]
        hu = np.array([x["crossing_hapU"] for x in rr]); cu = np.array([x["crossing_chrU"] for x in rr]); bn = np.array([x["crossing_best_n"] for x in rr])
        # longest uninterrupted run of points (50 kb grid) with >= 1 chrU crossing, ending at the DJ side
        run = 0
        for x in sorted(rr, key=lambda x: -x["pos"]):
            if x["crossing_chrU"] >= 1:
                run += 1
            else:
                break
        arm.append({"contig": c, "parent": "pat" if c.endswith("Hap1") else "mat", "distal_len_bp": a0[c], "n_points": len(rr),
                    "median_crossing_best_n": float(np.median(bn)), "median_crossing_chrU": float(np.median(cu)), "median_crossing_hapU": float(np.median(hu)),
                    "frac_points_chrU_ge1": round(float((cu >= 1).mean()), 3), "frac_points_hapU_ge1": round(float((hu >= 1).mean()), 3),
                    "points_with_0_chrU": int((cu == 0).sum()),
                    "chrU_contiguous_from_DJ_kb": run * 50,
                    "DJ_crossing_best_n": dj["crossing_best_n"], "DJ_crossing_chrU": dj["crossing_chrU"], "DJ_crossing_hapU": dj["crossing_hapU"],
                    "DJ_crossing_chrU_50kb5": dj["crossing_chrU_50kb5"]})
    with open(T / "bionano_lc3_distal_arm_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(arm[0]), delimiter="\t"); w.writeheader(); w.writerows(arm)

    # ---- molecules best-placed in the LC3 interval
    c, s0, e0 = LC3
    mrows = []
    for r in recs:
        if r["contig"] != c or not (r["rs"] < e0 + 200_000 and r["re"] > s0):
            continue
        st = r["sites"]
        inside = st[st < e0]
        arr = st[st >= e0]
        ba = r["best_alt"]
        mrows.append({"molecule": r["qry"], "conf": r["conf"], "ref_start": int(r["rs"]), "ref_end": int(r["re"]), "mol_len_bp": int(r["qlen"]),
                      "matched_labels": len(st), "labels_in_LC3": len(inside), "labels_in_array": len(arr),
                      "LC3_extent_bp": int(inside.max() - inside.min()) if len(inside) > 1 else 0,
                      "crosses_DJ_20kb3": bool(cross_ok(st, e0, 20_000, 3)), "crosses_DJ_50kb5": bool(cross_ok(st, e0, 50_000, 5)),
                      "n_tied_best": r["n_tied_best"], "chrU": r["chrU"], "hapU": r["hapU"],
                      "best_alt": f"{ba['contig']}:{ba['rs']/1e6:.3f}-{ba['re']/1e6:.3f}" if ba else "none",
                      "conf_minus_best_alt": round(r["conf"] - ba["conf"], 2) if ba else None})
    mrows.sort(key=lambda x: x["ref_start"])
    with open(T / "bionano_lc3_molecules.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mrows[0]), delimiter="\t"); w.writeheader(); w.writerows(mrows)

    # ---- consensus maps touching the LC3 interval (default run, conf >= 12; multimatch run for alternatives)
    crow = []
    for tag in ("irys_default", "irys_multimatch"):
        for r in parse_xmap(B / f"results/alignments/consensus_to_diploid.{tag}.xmap"):
            if key[r["ref"]] == c and r["rs"] < e0 and r["conf"] >= 12:
                crow.append({"run": tag, "map": r["qry"], "conf": r["conf"], "ref_start": int(r["rs"]), "ref_end": int(r["re"]),
                             "LC3_overlap_bp": int(min(r["re"], e0) - max(r["rs"], s0)), "continues_into_array": r["re"] > e0})
    mm_all = defaultdict(list)
    for r in parse_xmap(B / "results/alignments/consensus_to_diploid.irys_multimatch.xmap", {x["map"] for x in crow}):
        mm_all[r["qry"]].append((key[r["ref"]], r["rs"], r["re"], r["conf"]))
    for x in crow:
        oth = sorted([o for o in mm_all[x["map"]] if o[0] != c], key=lambda o: -o[3])[:4]
        x["top_other_placements"] = ";".join(f"{o[0]}:{o[1]/1e6:.2f}-{o[2]/1e6:.2f}({o[3]:.1f})" for o in oth)
    with open(T / "bionano_lc3_consensus_maps.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(crow[0]), delimiter="\t"); w.writeheader(); w.writerows(crow)

    lc = [x for x in rows if x["contig"] == c and x["pos"] < e0]
    summ = {
        "molecules_touching_distal_windows": len(touch),
        "lc3_points_50kb": len(lc),
        "lc3_points_with_0_chrU": sum(1 for x in lc if x["crossing_chrU"] == 0),
        "lc3_points_with_0_hapU": sum(1 for x in lc if x["crossing_hapU"] == 0),
        "lc3_molecules_best_placed": len(mrows),
        "lc3_molecules_chrU": sum(x["chrU"] for x in mrows), "lc3_molecules_hapU": sum(x["hapU"] for x in mrows),
        "lc3_max_single_molecule_extent_bp": max(x["LC3_extent_bp"] for x in mrows),
        "lc3_DJ_crossing": [x for x in rows if x["contig"] == c and x["is_DJ_boundary"]][0],
        "longest_molecule_any_bp": max(r["qlen"] for rs in by_mol.values() for r in rs),
        "arm_summary": {a["contig"]: {k: a[k] for k in ("median_crossing_chrU", "median_crossing_hapU", "frac_points_chrU_ge1", "frac_points_hapU_ge1", "DJ_crossing_chrU", "DJ_crossing_hapU")} for a in arm},
    }
    (T / "bionano_lc3_summary.json").write_text(json.dumps(summ, indent=2, default=float) + "\n")
    print(json.dumps(summ, indent=2, default=float))


if __name__ == "__main__":
    main()
