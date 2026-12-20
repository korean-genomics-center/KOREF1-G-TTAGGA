#!/usr/bin/env python3
"""Optical-map support of the concordant error regions (Discussion: "52 of the 153
concordant error regions have no support beyond the assembly's own reads (8.7 of
their 25.6 Mb)").

Re-implements section 3 of analyses/01_Assembly_QC/Validation_Coverage_Limits/
scripts/01_coverage_by_class.py (imported read-only for classes()/load_bed3_chr/
BN_COV; nothing is written there) on the regions in $ERRSET_DIR.
"""
import importlib.util
import os
from pathlib import Path

import pandas as pd

SRC = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/"
           "analyses/01_Assembly_QC/Validation_Coverage_Limits/scripts/01_coverage_by_class.py")
spec = importlib.util.spec_from_file_location("cov01", SRC)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

ERR = Path(os.environ["ERRSET_DIR"])
reg = pd.read_csv(ERR / "fig2_error_regions.tsv", sep="\t")
rows = []
for hap in (1, 2):
    cls = m.classes(hap)
    bn = m.load_bed3_chr(str(m.BN_COV).format(h=hap))
    for _, r in reg[reg["hap"] == hap].iterrows():
        s, e, c = int(r["start"]), int(r["end"]), r["chr"]
        cbp = m.cov(bn.get(c, []), s, e)
        dom = max(m.CLASSES, key=lambda k: m.cov(cls[c][k], s, e))
        rows.append((f"hap{hap}", c, s, e, e - s, dom, cbp, 100.0 * cbp / (e - s)))
df = pd.DataFrame(rows, columns=["hap", "chr", "start", "end", "size_bp", "dominant_class",
                                 "optical_covered_bp", "covered_pct"])
df.to_csv(ERR / "error_regions_optical_support.tsv", sep="\t", index=False, float_format="%.3f")
z = df[df.covered_pct == 0]
print(f"regions {len(df)}, span {df.size_bp.sum()/1e6:.2f} Mb; no optical coverage: {len(z)} "
      f"({z.size_bp.sum()/1e6:.2f} Mb) = {100*len(z)/len(df):.1f}%")
