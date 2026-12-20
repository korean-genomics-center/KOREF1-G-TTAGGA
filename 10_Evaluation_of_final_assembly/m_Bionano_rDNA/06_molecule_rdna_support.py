#!/usr/bin/env python3
"""Molecule-level support of the 11 KOREF1 rDNA arrays.

Input: work/molecules/aln/molecules.xmap (+ _r.cmap, _q.cmap) from 05_align_molecules.sh
       (366,886 deduplicated single-molecule maps from refineFinal1 *_q.cmap; RefAligner alignmolvref, Irys preset,
       -T 1e-9 => confidence >= 9, -BestRef 0 -MultiMatches 10).
For every molecule, all alignments with conf >= threshold are considered. Placement classes:
  best        : this record is the molecule's top-scoring alignment (ties kept)
  chrom_unique: best, and no alignment on a different chromosome scores within --delta of it
  hap_unique  : best, and no alignment at any other locus (incl. the homologous chromosome of the other haplotype)
                scores within --delta of it
Per array (same flank rules as 02): spanning molecules (anchored >= anchor_bp & >= anchor_labels in both flanks,
covering the whole array), junction molecules per side (anchored in that flank and >= 3 matched labels inside the
array), and maximum depth into the array from each side (lower bound on array length; in 45S units of 44,838 bp).
Writes results/tables/rdna_molecule_alignments.tsv, rdna_molecule_support.tsv and adds mol_* columns to
rdna_array_summary.tsv.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
from collections import defaultdict
from pathlib import Path

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation")
spec = importlib.util.spec_from_file_location("anch", D / "scripts/02_rdna_array_anchoring.py")
anch = importlib.util.module_from_spec(spec); spec.loader.exec_module(anch)
UNIT = anch.UNIT_BP


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--min-conf", type=float, default=9.0, help="alignmolvref -T 1e-9 => conf >= 9")
    ap.add_argument("--delta", type=float, default=3.0, help="competing alignment within this many log10 units => ambiguous")
    ap.add_argument("--anchor-bp", type=int, default=20_000)
    ap.add_argument("--anchor-labels", type=int, default=3)
    ap.add_argument("--junction-array-labels", type=int, default=3)
    return ap.parse_args()


def main():
    a = parse_args()
    W = D / "work"
    A = W / "molecules/aln"
    key = anch.read_key(W / "diploid_cmap/diploid_NTBSPQI_0kb_0labels_key.txt")
    rmaps = anch.read_cmap(A / "molecules_r.cmap")
    qmaps = anch.read_cmap(A / "molecules_q.cmap")
    censat = {h: anch.read_censat(p) for h, p in anch.CENSAT.items()}
    arrays = anch.derive_arrays(censat)

    recs = [r for r in anch.read_xmap(A / "molecules.xmap") if r["conf"] >= a.min_conf]
    by_mol = defaultdict(list)
    for r in recs:
        r["hap"], r["chrom"] = anch.contig_to_hap(key[r["ref"]])
        r["contig"] = key[r["ref"]]
        by_mol[r["qry"]].append(r)
    for mol, rs in by_mol.items():
        best = max(x["conf"] for x in rs)
        for r in rs:
            r["is_best"] = r["conf"] >= best - 1e-6
            others = [o for o in rs if o is not r and not (
                o["contig"] == r["contig"] and min(o["re"], r["re"]) - max(o["rs"], r["rs"]) > 0.5 * min(o["re"] - o["rs"], r["re"] - r["rs"]))]
            other_chrom = [o for o in others if o["chrom"] != r["chrom"]]
            r["chrom_unique"] = r["is_best"] and not any(o["conf"] >= r["conf"] - a.delta for o in other_chrom)
            r["hap_unique"] = r["is_best"] and not any(o["conf"] >= r["conf"] - a.delta for o in others)
            r["n_other_loci_within_delta"] = sum(o["conf"] >= r["conf"] - a.delta for o in others)

    contig_id = {v: k for k, v in key.items()}
    rows, support = [], []
    for arr in arrays:
        cname = arr["chrom"] + ("_Hap1" if arr["hap"] == "hap1" else "_Hap2")
        rid = contig_id[cname]
        rpos = rmaps[rid][1]
        s0, s1, L = arr["start"], arr["end"], arr["length"]
        cand = [r for r in recs if r["ref"] == rid and r["re"] > s0 - a.anchor_bp and r["rs"] < s1 + a.anchor_bp]
        for r in cand:
            qpos = qmaps[r["qry"]][1]
            pr = [(rpos[i - 1], qpos[j - 1]) for i, j in r["pairs"]]
            d_lab = sum(x < s0 for x, _ in pr); p_lab = sum(x >= s1 for x, _ in pr)
            in_lab = len(pr) - d_lab - p_lab
            ov = max(0, min(r["re"], s1) - max(r["rs"], s0))
            d_bp = max(0, min(r["re"], s0) - r["rs"]) if r["rs"] < s0 else 0
            p_bp = max(0, r["re"] - max(r["rs"], s1)) if r["re"] > s1 else 0
            if r["ori"] == "+":
                over_lo, over_hi = r["qs"], r["qlen"] - r["qe"]
            else:
                over_lo, over_hi = r["qlen"] - r["qs"], r["qe"]
            d_anc = d_bp >= a.anchor_bp and d_lab >= a.anchor_labels
            p_anc = p_bp >= a.anchor_bp and p_lab >= a.anchor_labels
            span = d_anc and p_anc and ov == L
            row = {"array_id": arr["array_id"], "parent": arr["parent"], "molecule_id": r["qry"], "confidence": r["conf"],
                   "orientation": r["ori"], "ref_start": int(r["rs"]), "ref_end": int(r["re"]), "mol_len_bp": int(r["qlen"]),
                   "matched_labels": len(pr), "array_overlap_bp": int(ov), "labels_in_array": in_lab,
                   "distal_flank_bp": int(d_bp), "distal_flank_labels": d_lab, "proximal_flank_bp": int(p_bp),
                   "proximal_flank_labels": p_lab, "distal_anchored": d_anc, "proximal_anchored": p_anc, "spans_array": span,
                   "distal_junction": d_anc and in_lab >= a.junction_array_labels and ov > 0,
                   "proximal_junction": p_anc and in_lab >= a.junction_array_labels and ov > 0,
                   "unaligned_toward_lower_bp": int(over_lo), "unaligned_toward_higher_bp": int(over_hi),
                   "is_best": r["is_best"], "chrom_unique": r["chrom_unique"], "hap_unique": r["hap_unique"],
                   "n_other_loci_within_delta": r["n_other_loci_within_delta"]}
            if span:
                da = max(t for t in pr if t[0] < s0); pa = min(t for t in pr if t[0] >= s1)
                row["implied_array_len_bp"] = int(L + abs(pa[1] - da[1]) - (pa[0] - da[0]))
            else:
                row["implied_array_len_bp"] = ""
            if ov > 0 or d_anc or p_anc:
                rows.append(row)

        def cnt(pred, cls):
            return sum(1 for r in rows if r["array_id"] == arr["array_id"] and pred(r) and r[cls])

        def maxdepth(side, cls):
            v = [r["array_overlap_bp"] for r in rows if r["array_id"] == arr["array_id"] and r[cls]
                 and r[f"{side}_junction"] and not r["spans_array"]]
            return max(v, default=0)
        rec = {"array_id": arr["array_id"], "parent": arr["parent"], "chrom": arr["chrom"], "array_len_bp": L}
        for cls in ("is_best", "chrom_unique", "hap_unique"):
            tag = {"is_best": "best", "chrom_unique": "chrU", "hap_unique": "hapU"}[cls]
            rec[f"mol_span_{tag}"] = cnt(lambda r: r["spans_array"], cls)
            rec[f"mol_distal_junction_{tag}"] = cnt(lambda r: r["distal_junction"], cls)
            rec[f"mol_proximal_junction_{tag}"] = cnt(lambda r: r["proximal_junction"], cls)
            rec[f"mol_max_depth_from_distal_{tag}_bp"] = maxdepth("distal", cls)
            rec[f"mol_max_depth_from_proximal_{tag}_bp"] = maxdepth("proximal", cls)
        # flank depth context: best-placed molecules anchored in each 100-kb flank window
        rec["mol_distal_flank_anchored_best"] = cnt(lambda r: r["distal_anchored"], "is_best")
        rec["mol_proximal_flank_anchored_best"] = cnt(lambda r: r["proximal_anchored"], "is_best")
        sp = [r for r in rows if r["array_id"] == arr["array_id"] and r["spans_array"] and r["is_best"]]
        rec["mol_span_implied_len_bp"] = ",".join(str(r["implied_array_len_bp"]) for r in sorted(sp, key=lambda r: -r["confidence"]))
        lb = max(rec["mol_max_depth_from_distal_chrU_bp"], rec["mol_max_depth_from_proximal_chrU_bp"])
        rec["mol_lower_bound_chrU_bp"] = lb
        rec["mol_lower_bound_chrU_units"] = round(lb / UNIT, 1)
        support.append(rec)

    out = D / "results/tables"

    def wtsv(path, rr):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rr)
    wtsv(out / "rdna_molecule_alignments.tsv", rows)
    wtsv(out / "rdna_molecule_support.tsv", support)

    # add mol_* columns to the per-array summary
    sp = out / "rdna_array_summary.tsv"
    with open(sp) as fh:
        summ = list(csv.DictReader(fh, delimiter="\t"))
    sup = {r["array_id"]: r for r in support}
    for s in summ:
        for k in [k for k in s if k.startswith("mol_")]:
            del s[k]
        for k, v in sup[s["array_id"]].items():
            if k.startswith("mol_"):
                s[k] = v
    wtsv(sp, summ)

    with open(W / "molecules/molecules_dedup.cmap") as fh:
        n_mol = next(int(l.split("\t")[1]) for l in fh if l.startswith("# Number of Consensus Nanomaps"))
    aligned = {r["qry"] for r in recs}
    js = {"min_conf": a.min_conf, "delta": a.delta, "n_molecules_input": n_mol, "n_molecules_aligned": len(aligned),
          "frac_aligned": round(len(aligned) / n_mol, 4),
          "n_molecules_best_hap_unique": len({r["qry"] for r in recs if r["hap_unique"]}),
          "n_molecules_best_chrom_unique": len({r["qry"] for r in recs if r["chrom_unique"]}),
          "arrays_spanned_by_best_molecule": [s["array_id"] for s in support if s["mol_span_best"] > 0],
          "arrays_spanned_by_chrom_unique_molecule": [s["array_id"] for s in support if s["mol_span_chrU"] > 0],
          "arrays_spanned_by_hap_unique_molecule": [s["array_id"] for s in support if s["mol_span_hapU"] > 0]}
    (out / "molecule_summary.json").write_text(json.dumps(js, indent=2))
    print(json.dumps(js, indent=2))


if __name__ == "__main__":
    main()
