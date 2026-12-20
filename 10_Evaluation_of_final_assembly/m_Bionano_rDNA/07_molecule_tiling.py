#!/usr/bin/env python3
"""Molecule tiling across the 11 KOREF1 rDNA arrays, with explicit handling of 45S-unit periodicity.

Inputs: molecule alignment of 05_align_molecules.sh (work/molecules/aln/molecules.{xmap,_r.cmap,_q.cmap}),
        diploid key, CenSat arrays (re-derived as in 02).

1. Placement uniqueness. The molecules touching any array were re-aligned (05b) with the same parameters plus
   -MultiMatchesDelta 20, so RefAligner also reports overlapping alternative placements shifted by >= 20 kb
   (e.g. by whole 45S units). A placement is
     offset-unique   : no alternative on the same contig at a different offset (>= 10 kb) within 3 log10 units
                       (XMAP confidence) of the placement;
     placement-unique: offset-unique AND no alternative at any other locus (other chromosome or the homologous
                       chromosome of the other haplotype) within 3 log10 units.
2. Non-periodic reference features. Inside each array, a reference label (alignment _r.cmap) is non-periodic if
   it has no partner one empirical unit period away (+/- 1.5 kb) on either side (period estimated per array as the
   lag 42-48 kb maximising partner labels).
3. Tiling paths (distal-flank-anchored molecule -> ... -> proximal-flank-anchored molecule), edges require
   overlap >= 20 kb and >= 3 reference labels matched by both molecules.
     lenient: all best placements (ties kept)
     strict : placement-unique placements only; every overlap must also contain >= 1
              non-periodic reference label matched by both molecules.
   The widest path (maximal minimum overlap) is reported; if none exists, the reach from each flank and the
   break interval are reported.
4. Alternative array lengths L' = L + k*U (k = -6..+6): excluded if (a) a spanning molecule's implied length is
   outside L' +/- max(3% L', U/2), or (b) a one-sided flank-anchored molecule's aligned depth into the array
   exceeds L'. For pairs of distal- and proximal-anchored molecules that would overlap under L', the label
   agreement of the overlap is compared with k = 0 (agreement = fraction of labels in the overlap matched within
   tol between the two molecules).
5. Per-position depth (1-kb bins, array +/- 200 kb): best placements weighted 1/(number of tied loci),
   chromosome-unique, and strict placements; genome-wide mean depth of best placements for scale.
Outputs: results/tables/rdna_tiling_summary.tsv, rdna_tiling_placements.tsv, rdna_tiling_lengths.tsv,
         rdna_depth_1kb.tsv.gz, tiling_summary.json; adds tiling_* columns to rdna_array_summary.tsv.
"""
from __future__ import annotations

import bisect
import csv
import gzip
import heapq
import importlib.util
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation")
spec = importlib.util.spec_from_file_location("anch", D / "scripts/02_rdna_array_anchoring.py")
anch = importlib.util.module_from_spec(spec); spec.loader.exec_module(anch)
U0 = anch.UNIT_BP
MIN_CONF, DELTA = 9.0, 3.0
ANCHOR_BP, ANCHOR_LAB = 20_000, 3
OV_BP, OV_LAB = 20_000, 3
TOL, FN, FP = 1200.0, 0.15, 1.6e-5          # FP per bp
FLANK_DEPTH = 200_000
BIN = 1000


def period(lab, lo=40_000, hi=48_000, tol=600):
    lab = np.array(sorted(lab))
    best, bl = 0, U0
    for lag in range(lo, hi + 1, 100):
        idx = np.searchsorted(lab, lab + lag - tol)
        ok = (idx < len(lab)) & (np.abs(lab[np.clip(idx, 0, len(lab) - 1)] - (lab + lag)) <= tol)
        if ok.sum() > best:
            best, bl = ok.sum(), lag
    return bl


def widest_path(nodes, edges, starts, ends):
    """maximise the minimum edge weight (overlap bp) from any start to any end"""
    best = {n: -1.0 for n in nodes}
    prev = {}
    h = []
    for s in starts:
        best[s] = float("inf"); heapq.heappush(h, (-best[s], s))
    while h:
        w, u = heapq.heappop(h); w = -w
        if w < best[u]:
            continue
        for v, ew in edges.get(u, []):
            nw = min(w, ew)
            if nw > best[v]:
                best[v] = nw; prev[v] = u; heapq.heappush(h, (-nw, v))
    fin = [e for e in ends if best[e] >= 0]
    if not fin:
        return None
    e = max(fin, key=lambda x: best[x])
    path = [e]
    while path[-1] in prev:
        path.append(prev[path[-1]])
    return path[::-1]


def main():
    import argparse
    global DELTA
    ap = argparse.ArgumentParser()
    ap.add_argument("--delta", type=float, default=3.0, help="log10 margin for uniqueness calls")
    ap.add_argument("--tag", default="", help="if set: sensitivity run, write *_<tag>.tsv only (summary not updated)")
    a = ap.parse_args()
    DELTA = a.delta
    sfx = f"_{a.tag}" if a.tag else ""
    W = D / "work"; A = W / "molecules/aln"; out = D / "results/tables"
    key = anch.read_key(W / "diploid_cmap/diploid_NTBSPQI_0kb_0labels_key.txt")
    cid = {v: k for k, v in key.items()}
    rmaps = anch.read_cmap(A / "molecules_r.cmap")
    qmaps = anch.read_cmap(A / "molecules_q.cmap")
    censat = {h: anch.read_censat(p) for h, p in anch.CENSAT.items()}
    arrays = anch.derive_arrays(censat)
    recs = [r for r in anch.read_xmap(A / "molecules.xmap") if r["conf"] >= MIN_CONF]
    by_mol = defaultdict(list)
    for r in recs:
        r["hap"], r["chrom"] = anch.contig_to_hap(key[r["ref"]])
        by_mol[r["qry"]].append(r)
    for rs in by_mol.values():
        b = max(x["conf"] for x in rs)
        nb = sum(1 for x in rs if x["conf"] >= b - 1e-6)
        for r in rs:
            r["is_best"] = r["conf"] >= b - 1e-6
            r["w_best"] = 1.0 / nb if r["is_best"] else 0.0
            oth = [o for o in rs if o is not r and o["chrom"] != r["chrom"]]
            r["chrom_unique"] = r["is_best"] and not any(o["conf"] >= r["conf"] - 3.0 for o in oth)  # same as 06
    # alternative placements (MultiMatchesDelta run on array-touching molecules)
    mm = defaultdict(list)
    for r in anch.read_xmap(W / "molecules/aln_rdna_mm/molecules.xmap"):
        if r["conf"] >= MIN_CONF:
            r["contig"] = key[r["ref"]]
            mm[r["qry"]].append(r)

    def anchor(r):
        return (r["rs"] - r["qs"]) if r["ori"] == "+" else (r["rs"] + r["qs"])

    def uniqueness(r):
        a0 = anchor(r); self_c = r["conf"]; alt_same = alt_other = -1.0; alt_shift = None
        for o in mm.get(r["qry"], []) + by_mol[r["qry"]]:
            same = o["ref"] == r["ref"] and o["ori"] == r["ori"] and abs(anchor(o) - a0) < 10_000
            if same:
                self_c = max(self_c, o["conf"]); continue
            if o["ref"] == r["ref"]:
                if o["conf"] > alt_same:
                    alt_same, alt_shift = o["conf"], anchor(o) - a0
            else:
                alt_other = max(alt_other, o["conf"])
        off_u = alt_same < self_c - DELTA
        pl_u = off_u and alt_other < self_c - DELTA
        return self_c, alt_same, alt_shift, alt_other, off_u, pl_u

    # genome-wide mean depth of best placements
    glen = sum(v[0] for v in rmaps.values())
    gdepth = sum((r["re"] - r["rs"]) * r["w_best"] for r in recs) / glen

    place_rows, summ_rows, len_rows, depth_rows, js = [], [], [], [], {"genome_mean_depth_best": round(gdepth, 2)}
    for arr in arrays:
        cname = arr["chrom"] + ("_Hap1" if arr["hap"] == "hap1" else "_Hap2")
        rid = cid[cname]
        R = np.array(rmaps[rid][1])
        s0, s1, L = arr["start"], arr["end"], arr["length"]
        inarr = R[(R >= s0) & (R < s1)]
        U = period(inarr) if L >= 3 * U0 else U0   # too few units to estimate a period in short arrays
        # non-periodic reference labels
        nonper = set()
        for x in inarr:
            ok = False
            for y in (x + U, x - U):
                if s0 <= y < s1:
                    j = np.searchsorted(R, y - 1500)
                    if j < len(R) and R[j] <= y + 1500:
                        ok = True
            if not ok:
                nonper.add(float(x))
        # placements on this contig touching the array (+ anchor margin)
        P_list = []
        for r in recs:
            if r["ref"] != rid or not r["is_best"] or r["re"] <= s0 - ANCHOR_BP or r["rs"] >= s1 + ANCHOR_BP:
                continue
            qpos = qmaps[r["qry"]][1]
            pairs = [(rmaps[rid][1][i - 1], qpos[j - 1]) for i, j in r["pairs"]]
            refm = [p[0] for p in pairs]
            d_lab = sum(x < s0 for x in refm); p_lab = sum(x >= s1 for x in refm)
            ov = max(0, min(r["re"], s1) - max(r["rs"], s0))
            d_bp = max(0, min(r["re"], s0) - r["rs"]) if r["rs"] < s0 else 0
            p_bp = max(0, r["re"] - max(r["rs"], s1)) if r["re"] > s1 else 0
            d_anc = d_bp >= ANCHOR_BP and d_lab >= ANCHOR_LAB
            p_anc = p_bp >= ANCHOR_BP and p_lab >= ANCHOR_LAB
            if ov <= 0 and not (d_anc or p_anc):
                continue
            self_c, alt_same, alt_shift, alt_other, off_u, pl_u = uniqueness(r)
            row = {"array_id": arr["array_id"], "parent": arr["parent"], "molecule_id": r["qry"], "confidence": r["conf"],
                   "ref_start": int(r["rs"]), "ref_end": int(r["re"]), "array_overlap_bp": int(ov),
                   "distal_anchored": d_anc, "proximal_anchored": p_anc, "chrom_unique": r["chrom_unique"],
                   "tie_weight": round(r["w_best"], 3), "conf_placement_mm": self_c,
                   "best_alt_conf_same_contig": alt_same if alt_same >= 0 else "",
                   "best_alt_shift_bp": int(alt_shift) if alt_shift is not None else "",
                   "best_alt_shift_units": round(alt_shift / U, 2) if alt_shift is not None else "",
                   "best_alt_conf_other_locus": alt_other if alt_other >= 0 else "",
                   "offset_unique": off_u, "placement_unique": pl_u, "strict": pl_u}
            place_rows.append(row)
            P_list.append((row, set(refm), r))

        def build(mode):
            items = [(row, rm) for row, rm, _ in P_list if (row["strict"] if mode == "strict" else True)]
            nodes = list(range(len(items)))
            edges = defaultdict(list)
            for i, (a_, ra) in enumerate(items):
                for j, (b_, rb) in enumerate(items):
                    if i == j or b_["ref_end"] <= a_["ref_end"]:
                        continue
                    o0, o1 = max(a_["ref_start"], b_["ref_start"]), min(a_["ref_end"], b_["ref_end"])
                    if o1 - o0 < OV_BP:
                        continue
                    shared = {x for x in ra & rb if o0 <= x <= o1}
                    if len(shared) < OV_LAB:
                        continue
                    # strict: the overlap must contain a shared label that is not explained by unit periodicity
                    # (a non-periodic array label, or a flank label outside the array)
                    if mode == "strict" and not ({x for x in shared if x < s0 or x >= s1} | (shared & nonper)):
                        continue
                    edges[i].append((j, o1 - o0))
            starts = [i for i, (x, _) in enumerate(items) if x["distal_anchored"]]
            ends = [i for i, (x, _) in enumerate(items) if x["proximal_anchored"]]
            path = widest_path(nodes, edges, starts, ends)
            # reach from each side
            def reach(srcs, forward=True):
                seen = set(srcs); stack = list(srcs)
                rev = defaultdict(list)
                for u, vs in edges.items():
                    for v, _ in vs:
                        rev[v].append(u)
                while stack:
                    u = stack.pop()
                    nxt = [v for v, _ in edges.get(u, [])] if forward else rev.get(u, [])
                    for v in nxt:
                        if v not in seen:
                            seen.add(v); stack.append(v)
                return seen
            rd = reach(starts, True); rp = reach(ends, False)
            far_d = max([items[i][0]["ref_end"] for i in rd], default=s0)
            far_p = min([items[i][0]["ref_start"] for i in rp], default=s1)
            res = {"n_molecules": len(items), "path_found": path is not None, "reach_distal": int(far_d),
                   "reach_proximal": int(far_p), "path_ids": [items[i][0]["molecule_id"] for i in path] if path else []}
            if path:
                ovs, labs = [], []
                for u, v in zip(path, path[1:]):
                    a_, ra = items[u]; b_, rb = items[v]
                    o0, o1 = max(a_["ref_start"], b_["ref_start"]), min(a_["ref_end"], b_["ref_end"])
                    ovs.append(o1 - o0); labs.append(len({x for x in ra & rb if o0 <= x <= o1}))
                res.update({"path_n": len(path), "path_molecules": ",".join(items[i][0]["molecule_id"] for i in path),
                            "path_min_overlap_bp": min(ovs) if ovs else "", "path_min_overlap_labels": min(labs) if labs else "",
                            "break_start": "", "break_end": ""})
            else:
                res.update({"path_n": 0, "path_molecules": "", "path_min_overlap_bp": "", "path_min_overlap_labels": "",
                            "break_start": int(min(far_d, s1)), "break_end": int(max(far_p, s0))})
            return res, items

        res_l, items_l = build("lenient")
        res_s, items_s = build("strict")

        # depth tracks
        w0, w1 = s0 - FLANK_DEPTH, s1 + FLANK_DEPTH
        nb = (w1 - w0) // BIN + 1
        dep = {k: np.zeros(nb) for k in ("best", "chrU", "strict")}
        for r in recs:
            if r["ref"] != rid or not r["is_best"] or r["re"] <= w0 or r["rs"] >= w1:
                continue
            b0 = max(0, int((r["rs"] - w0) // BIN)); b1 = min(nb, int((r["re"] - w0) // BIN) + 1)
            dep["best"][b0:b1] += r["w_best"]
            if r["chrom_unique"]:
                dep["chrU"][b0:b1] += 1
        strict_ids = {row["molecule_id"] for row, _, _ in P_list if row["strict"]}
        for r in recs:
            if r["ref"] == rid and r["is_best"] and r["qry"] in strict_ids and r["re"] > w0 and r["rs"] < w1:
                b0 = max(0, int((r["rs"] - w0) // BIN)); b1 = min(nb, int((r["re"] - w0) // BIN) + 1)
                dep["strict"][b0:b1] += 1
        pos = w0 + np.arange(nb) * BIN
        ina = (pos >= s0) & (pos < s1)
        fl = ((pos >= w0) & (pos < s0)) | ((pos >= s1) & (pos < w1))
        for i in range(nb):
            depth_rows.append((arr["array_id"], int(pos[i]), round(dep["best"][i], 2), int(dep["chrU"][i]), int(dep["strict"][i])))

        # alternative lengths
        spans_impl = []
        for row, _, r in P_list:
            if row["distal_anchored"] and row["proximal_anchored"] and row["array_overlap_bp"] == L and row["chrom_unique"]:
                qpos = qmaps[r["qry"]][1]
                pr = [(rmaps[rid][1][i - 1], qpos[j - 1]) for i, j in r["pairs"]]
                da = max(t for t in pr if t[0] < s0); pa = min(t for t in pr if t[0] >= s1)
                spans_impl.append(L + abs(pa[1] - da[1]) - (pa[0] - da[0]))
        dd = [r["array_overlap_bp"] for r, _, _ in P_list if r["distal_anchored"] and not r["proximal_anchored"] and r["strict"]]
        pd_ = [r["array_overlap_bp"] for r, _, _ in P_list if r["proximal_anchored"] and not r["distal_anchored"] and r["strict"]]
        lb = max(dd + pd_, default=0)
        # size discordances (unit-scale indels) inside the strict-path molecules
        disc_tot = 0.0; disc_max = 0.0
        recmap = {row["molecule_id"]: r for row, _, r in P_list}
        for mid in res_s["path_ids"]:
            r = recmap[mid]; qpos = qmaps[r["qry"]][1]
            pr = [(rmaps[rid][1][i - 1], qpos[j - 1]) for i, j in r["pairs"]]
            dif = [abs(pr[i + 1][1] - pr[i][1]) - (pr[i + 1][0] - pr[i][0]) for i in range(len(pr) - 1)]
            big = [abs(x) for x in dif if abs(x) > 10_000]
            disc_tot += sum(big); disc_max = max([disc_max] + big)
        compat = []
        for k in range(-6, 7):
            Lk = L + k * U
            if Lk <= 0:
                continue
            status = "compatible"
            if spans_impl and not any(abs(x - Lk) <= max(0.03 * Lk, U / 2) for x in spans_impl):
                status = "excluded_by_spanning_molecule"
            elif lb > Lk + 2000:
                status = "excluded_by_one_sided_depth"
            elif not spans_impl and res_s["path_found"] and k != 0 and abs(k) * U > disc_tot + U / 2:
                status = "excluded_by_strict_tiling"
            elif not spans_impl and not res_s["path_found"]:
                status = "compatible_untestable_no_strict_path"
            len_rows.append({"array_id": arr["array_id"], "k_units": k, "unit_bp": U, "array_len_bp": int(Lk), "status": status})
            if status.startswith("compatible"):
                compat.append(k)

        srow = {"array_id": arr["array_id"], "parent": arr["parent"], "array_len_bp": L, "unit_period_bp": U,
                "n_nonperiodic_ref_labels": len(nonper), "n_ref_labels_in_array": int(len(inarr)),
                "n_placements": len(P_list),
                "n_offset_unique": sum(1 for r, _, _ in P_list if r["offset_unique"]),
                "n_offset_unique_internal": sum(1 for r, _, _ in P_list if r["offset_unique"] and not (r["distal_anchored"] or r["proximal_anchored"])),
                "n_internal": sum(1 for r, _, _ in P_list if not (r["distal_anchored"] or r["proximal_anchored"])),
                "lenient_path": res_l["path_found"], "lenient_path_n": res_l["path_n"],
                "lenient_min_overlap_bp": res_l["path_min_overlap_bp"], "lenient_min_overlap_labels": res_l["path_min_overlap_labels"],
                "lenient_break": f"{res_l['break_start']}-{res_l['break_end']}" if not res_l["path_found"] else "",
                "strict_path": res_s["path_found"], "strict_path_n": res_s["path_n"],
                "strict_path_molecules": res_s["path_molecules"],
                "strict_min_overlap_bp": res_s["path_min_overlap_bp"], "strict_min_overlap_labels": res_s["path_min_overlap_labels"],
                "strict_break": ("" if res_s["path_found"] else
                                 (f"gap {res_s['break_start']}-{res_s['break_end']}" if res_s["reach_distal"] < res_s["reach_proximal"]
                                  else f"reaches overlap {res_s['reach_proximal']}-{res_s['reach_distal']} without a non-periodic shared label")),
                "strict_reach_from_distal_bp": min(L, max(0, res_s["reach_distal"] - s0)),
                "strict_reach_from_proximal_bp": min(L, max(0, s1 - res_s["reach_proximal"])),
                "strict_path_max_indel_bp": int(disc_max),
                "depth_best_flank_mean": round(float(dep["best"][fl].mean()), 2),
                "depth_best_array_mean": round(float(dep["best"][ina].mean()), 2),
                "depth_best_array_min": round(float(dep["best"][ina].min()), 2),
                "depth_chrU_array_min": int(dep["chrU"][ina].min()),
                "depth_strict_array_min": int(dep["strict"][ina].min()),
                "depth_array_over_flank": round(float(dep["best"][ina].mean() / max(dep["best"][fl].mean(), 1e-9)), 2),
                "spanning_implied_len_bp": ",".join(str(int(x)) for x in spans_impl),
                "strict_one_sided_lower_bound_bp": lb,
                "compatible_k_units": ",".join(str(k) for k in compat),
                # k range tested is -6..+6; a bound at the edge of the range means "not bounded by the molecules"
                "compatible_len_min_bp": (int(L + min(compat) * U) if compat and min(compat) > -6 else
                                          (f">={lb}" if compat else "")),
                "compatible_len_max_bp": (int(L + max(compat) * U) if compat and max(compat) < 6 else "unbounded")}
        summ_rows.append(srow)

    def wtsv(path, rr):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rr)
    wtsv(out / f"rdna_tiling_summary{sfx}.tsv", summ_rows)
    wtsv(out / f"rdna_tiling_placements{sfx}.tsv", place_rows)
    wtsv(out / f"rdna_tiling_lengths{sfx}.tsv", len_rows)
    if a.tag:
        print(json.dumps({"delta": DELTA, "arrays_strict_path": [r["array_id"] for r in summ_rows if r["strict_path"]]}, indent=2))
        return
    with gzip.open(out / "rdna_depth_1kb.tsv.gz", "wt") as fh:
        fh.write("array_id\tbin_start\tdepth_best_weighted\tdepth_chrom_unique\tdepth_strict\n")
        for t in depth_rows:
            fh.write("\t".join(map(str, t)) + "\n")
    sp_ = out / "rdna_array_summary.tsv"
    with open(sp_) as fh:
        summ = list(csv.DictReader(fh, delimiter="\t"))
    tmap = {r["array_id"]: r for r in summ_rows}
    keep = ["unit_period_bp", "n_nonperiodic_ref_labels", "n_offset_unique_internal", "n_internal", "lenient_path",
            "lenient_path_n", "lenient_min_overlap_bp", "lenient_min_overlap_labels", "strict_path", "strict_path_n",
            "strict_min_overlap_bp", "strict_min_overlap_labels", "strict_break", "strict_reach_from_distal_bp",
            "strict_reach_from_proximal_bp", "strict_path_max_indel_bp", "depth_best_flank_mean",
            "depth_best_array_mean", "depth_best_array_min", "depth_strict_array_min", "depth_array_over_flank",
            "compatible_k_units", "compatible_len_min_bp", "compatible_len_max_bp"]
    for s in summ:
        for k in [k for k in s if k.startswith("tiling_")]:
            del s[k]
        for k in keep:
            s["tiling_" + k] = tmap[s["array_id"]][k]
    wtsv(sp_, summ)
    js.update({"n_arrays_lenient_path": sum(r["lenient_path"] for r in summ_rows),
               "n_arrays_strict_path": sum(r["strict_path"] for r in summ_rows),
               "arrays_strict_path": [r["array_id"] for r in summ_rows if r["strict_path"]],
               "params": {"tol_bp": TOL, "FN": FN, "FP_per_100kb": FP * 1e5, "delta_log10": DELTA, "min_overlap_bp": OV_BP,
                          "min_overlap_labels": OV_LAB, "anchor_bp": ANCHOR_BP, "anchor_labels": ANCHOR_LAB}})
    (out / "tiling_summary.json").write_text(json.dumps(js, indent=2))
    print(json.dumps(js, indent=2))


if __name__ == "__main__":
    main()
