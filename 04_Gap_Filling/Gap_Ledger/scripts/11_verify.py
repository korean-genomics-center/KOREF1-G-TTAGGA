#!/usr/bin/env python3
"""11_verify.py - consistency checks on the ledger; prints PASS/FAIL lines (logs/10_verify.log)."""
import csv
from pathlib import Path
L = str(Path(__file__).resolve().parents[1])
rd = lambda f: list(csv.DictReader(open(f"{L}/{f}"), delimiter="\t"))
led, inn, lc, ac = rd("results/gap_ledger.tsv"), rd("results/process_internal_gaps.tsv"), rd("work/lineage_check.tsv"), rd("work/anchor_check.tsv")
ok = lambda c, m: print(("PASS " if c else "FAIL ") + m)
for h in ("hap1", "hap2"):
    pre = [l for l in open(f"{L}/work/nscan/{h}.pre.nruns.bed")]
    rows = [r for r in led if r["haplotype"] == h]
    ok(len(pre) == len(rows), f"{h}: {len(pre)} N-runs in pre-scaffold = {len(rows)} ledger rows")
    ok(all(r["round_closed"] for r in rows), f"{h}: every pre gap has a closing round")
    ok(sum(int(r["n_run_bp"]) for r in rows) == sum(int(l.split()[3]) if len(l.split()) > 3 else int(l.split()[2]) - int(l.split()[1]) for l in pre), f"{h}: N bp total matches pre-scaffold")
    for lab in ("R9", "gapclosed", "final"):
        n = sum(1 for _ in open(f"{L}/work/nscan/{h}.{lab}.nruns.bed"))
        ok(n == 0, f"{h}: {n} N-runs left in {lab}")
    ok(all(r["final_start"] != "" for r in rows), f"{h}: all ledger rows lifted to final")
n = sum(1 for _ in open(f"{L}/work/nscan/dip.final.nruns.bed")); ok(n == 0, f"diploid final: {n} N-runs")
ok(all(r["consistent"] == "True" for r in lc), f"lineage_check: {len(lc)} steps consistent with N-run scan")
ok(all(r["closed_in"] for r in inn), f"process-internal gaps: {len(inn)} rows, all closed")
bad = [r["gap_id"] for r in ac if r["left_anchor_match"].startswith("False") or r["right_anchor_match"].startswith("False")]
ok(not bad, f"anchor_check: gap-closed anchors equal original flank ends ({len(ac)} intervals) {bad}")
