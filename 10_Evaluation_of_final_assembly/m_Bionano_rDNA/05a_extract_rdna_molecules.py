#!/usr/bin/env python3
"""Write work/molecules/rdna_molecules.cmap: the molecules having any placement listed in
results/tables/rdna_molecule_alignments.tsv (from 06), for re-alignment with -MultiMatchesDelta (05b)."""
import csv
from pathlib import Path
D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation")
ids = {r["molecule_id"] for r in csv.DictReader(open(D / "results/tables/rdna_molecule_alignments.tsv"), delimiter="\t")}
with open(D / "work/molecules/molecules_dedup.cmap") as fh, open(D / "work/molecules/rdna_molecules.cmap", "w") as fo:
    for l in fh:
        if l.startswith("#"):
            fo.write(f"# Number of Consensus Nanomaps:\t{len(ids)}\n" if l.startswith("# Number of Consensus") else l)
        elif l.split("\t")[0].strip() in ids:
            fo.write(l)
print(len(ids))
