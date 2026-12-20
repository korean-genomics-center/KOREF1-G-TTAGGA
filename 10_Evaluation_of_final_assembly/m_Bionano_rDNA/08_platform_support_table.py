#!/usr/bin/env python3
"""08_platform_support_table.py - one rule for Bionano, OpGen and ONT on the 11 rDNA arrays (input of Figure 13).
Only uniquely placed molecules/reads count: Bionano hap_unique best placement (no other locus within 3 log10 units), OpGen no
alternative within 3.0 score units, ONT MAPQ >= 20 on the diploid assembly. Anchor: >= 20 kb in the flank.
 junction = anchored in one flank and entering the array (Bionano >= 3 labels, OpGen >= 2 sites, ONT >= 10 kb rDNA)
 crossing = anchored in both flanks
 reach    = deepest extent into the array from that flank (capped at the assembled length)
Output: results/tables/figS8_{support,molecules,crossing_lengths}.tsv"""
import re
from pathlib import Path
import pandas as pd
A = Path(__file__).resolve().parents[1]; B = A.parent
arr = pd.read_csv(A / "results/tables/rdna_arrays.tsv", sep="\t").set_index("array_id")
rows, mol = [], []

def add(aid, pf, m, d, x, p, rs, re_, rd, rp, L=None, lab=None):
    mol.append((aid, pf, m, d, x, p, rs, re_, rd, rp, L, lab))

b = pd.read_csv(A / "results/tables/rdna_molecule_alignments.tsv", sep="\t")
b = b[b.is_best & b.hap_unique]
for r in b.itertuples():
    if not (r.spans_array or r.distal_junction or r.proximal_junction): continue
    s, e = arr.loc[r.array_id, ["start", "end"]]
    d, p = r.distal_junction or r.spans_array, r.proximal_junction or r.spans_array
    add(r.array_id, "Bionano", r.molecule_id, d, r.spans_array, p, r.ref_start, r.ref_end,
        min(r.ref_end, e) - s if d else 0, e - max(r.ref_start, s) if p else 0, r.implied_array_len_bp if r.spans_array else None)
o = pd.read_csv(B / "27_OpGen_rDNA_Validation/results/tables/opgen_rdna_junction_molecules.tsv", sep="\t")
o = o[o.accepted & (o.n_alt_within_delta == 0)]
for r in o.itertuples():
    n = arr.loc[r.array_id, "length"]
    L = n + r.spanning_mol_gap_bp - r.spanning_ref_gap_bp if r.spanning else None
    add(r.array_id, "OpGen", r.molecule, r.junction_distal or r.spanning, r.spanning, r.junction_proximal or r.spanning, r.ref_start_bp, r.ref_end_bp,
        n if r.spanning else r.extent_from_distal_bp, n if r.spanning else r.extent_from_proximal_bp, L)
t = pd.read_csv(B / "21_rDNA_CopyNumber/work/ontanchor/ont_anchor_reads.tsv", sep="\t")
sp = pd.read_csv(B / "21_rDNA_CopyNumber/results/tables/rdna_ont_spanning_reads.tsv", sep="\t")
sp["L"] = sp.read_measured_array_len_bp.astype(str).str.replace("~", "").astype(float)
SP = {(r.array_id, r.read): r.L for r in sp.itertuples()}
# 345f6421 belongs to the second pat chr22 array (analysis 21, chr13_chr22_check); its chr13 DJ anchor is a paralogue
CH22 = [k for k in SP if k[0].startswith("hap1__chr22")][0]
t = t[~((t["read"] == CH22[1]) & (t.array_id != CH22[0]))]
t = t[t.array_id.isin(arr.index)]
for (aid, rd), g in t.groupby(["array_id", "read"]):
    s, e, n = arr.loc[aid, ["start", "end", "length"]]
    x = (aid, rd) in SP
    q = g if x else g[(g.mapq >= 20) & (g.ext_rdna_bp >= 10000)]
    if q.empty: continue
    D, P = q[q.side == "DJ"], q[q.side == "PJ"]
    d, p = x or len(D) > 0, x or len(P) > 0
    rs = s - D.anchor_ref_bp.max() if len(D) else e - min(P.ext_rdna_bp.max(), n)
    re_ = e + P.anchor_ref_bp.max() if len(P) else s + min(D.ext_rdna_bp.max(), n)
    add(aid, "ONT", rd, d, x, p, rs, re_, n if x else (min(D.ext_rdna_bp.max(), n) if len(D) else 0),
        n if x else (min(P.ext_rdna_bp.max(), n) if len(P) else 0), SP.get((aid, rd)))
M = pd.DataFrame(mol, columns="array_id platform molecule distal crossing proximal ref_start ref_end reach_distal_bp reach_proximal_bp measured_len_bp x".split()).drop(columns="x")
M.to_csv(A / "results/tables/figS8_molecules.tsv", sep="\t", index=False)
u = pd.read_csv(B / "21_rDNA_CopyNumber/results/tables/assembled_units_per_array.tsv", sep="\t").set_index("array_id")
for aid, a in arr.iterrows():
    for pf in ("Bionano", "OpGen", "ONT"):
        g = M[(M.array_id == aid) & (M.platform == pf)]
        L = g.measured_len_bp.dropna()
        rows.append((aid, a.parent, a.chrom, a.length, u.loc[aid, "n_coding_units"], pf, int(g.distal.sum()), int(g.crossing.sum()), int(g.proximal.sum()),
                     g.reach_distal_bp.max() if len(g) else 0, g.reach_proximal_bp.max() if len(g) else 0, L.min(), L.median(), L.max()))
S = pd.DataFrame(rows, columns="array_id parent chrom assembled_bp units platform distal_n crossing_n proximal_n reach_distal_bp reach_proximal_bp measured_min measured_median measured_max".split())
S.to_csv(A / "results/tables/figS8_support.tsv", sep="\t", index=False)
print(S.to_string())
