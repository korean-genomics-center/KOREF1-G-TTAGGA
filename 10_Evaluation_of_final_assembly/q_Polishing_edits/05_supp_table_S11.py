"""Table 3: edits and k-mer quality after every polishing step."""
import csv
from pathlib import Path
A = Path(__file__).resolve().parents[2]; O = A / "31_Polishing_EditCounts/results"
ed = list(csv.DictReader(open(O / "polishing_edits_by_round.tsv"), delimiter="\t"))
qv = {(r["stage"].split("_", 1)[1].replace("_Manual", "_manual"), r["haplotype"][:4]): r for r in csv.DictReader(open(A / "28_QV_RawReads_k21_k31/results/tables/qv_by_polishing_stage.tsv"), delimiter="\t")}
rp = {}
for r in csv.DictReader(open(O / "manual_replacements_detail.tsv"), delimiter="\t"):
    k = [c for c in r if "round" in c.lower()][0], [c for c in r if c.lower().startswith("hap")][0]
    rp.setdefault((r[k[0]], r[k[1]][:4]), []).append(r)
H = ["Order", "Round", "Step", "Haplotype", "Edits applied", "SNVs", "Indels (<50 bp)", "SVs (≥50 bp) or replaced segments", "Net change (bp)", "QV (k = 31)", "Change in QV", "QV (k = 21)", "Assembly 31-mers without read support"]
rows, prev = [H], {}
for h, n in (("hap1", "Paternal"), ("hap2", "Maternal")):
    q = qv["GapClosed", h]; prev[h] = float(q["QV_hybrid_gt1_k31"]); rows.append(["0", "–", "Gap-closed assembly (before polishing)", n, "–", "–", "–", "–", "–", f"{prev[h]:.2f}", "–", f"{float(q['QV_hybrid_gt1_k21']):.2f}", q["err_hybrid_gt1_k31"]])
S = {"SV": "Structural variants", "SNV": "SNVs and small indels", "manual": "Contig replacement"}
for r in ed:
    h = r["haplotype"][:4]; q = qv[f"{r['round']}_{r['step']}", h]; v = float(q["QV_hybrid_gt1_k31"])
    rows.append([r["order"], r["round"][1:], S[r["step"]], "Paternal" if h == "hap1" else "Maternal", r["n_edits"], *[("–" if r[c] == "NA" else r[c]) for c in ("n_snv", "n_indel", "n_sv_or_replacement")], r["net_bp_change"], f"{v:.2f}", f"{v - prev[h]:+.2f}".replace("-0.00", "0.00"), f"{float(q['QV_hybrid_gt1_k21']):.2f}", q["err_hybrid_gt1_k31"]]); prev[h] = v
(O / "Supplementary_Table_11.tsv").write_text("\n".join("\t".join(r) for r in rows) + "\n")
N = ["QV was computed after every step with one recipe: Merqury, hybrid database of Illumina and HiFi k-mers that each occurred more than once in unprocessed reads (Supplementary Table 2b).",
     "Rounds 1 to 4 and 8 are the five rounds of structural-variant and SNV polishing. Rounds 5 to 7 replaced 2-kb windows of low QV with contigs of the local re-assemblies, with anchors of 50, 200 and 500 kb on both sides.",
     "Structural-variant steps inserted sequence that had not yet been polished, so QV fell slightly and recovered in the SNV step that followed. Edits of 50 bp or more that were applied in an SNV step are listed as SVs."]
(O / "Supplementary_Table_11_notes.txt").write_text("\n".join(N) + "\n")
assert len(rows) == 29 and rows[-2][9] == "67.45" and rows[-1][9] == "67.89"
