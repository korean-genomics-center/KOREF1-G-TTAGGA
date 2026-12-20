#!/usr/bin/env python3
"""Collect single-molecule maps from Bionano refineFinal1 *_q.cmap files (molecules that were
aligned to each consensus contig during refinement) and write one deduplicated molecule CMAP.
Pass 1: duplicates by ID (same molecule ID in several contigs' _q.cmap; checked for identical length/NumSites).
Pass 2: duplicates by content (different IDs, identical length and label positions; 24,538 such pairs exist,
IDs offset by a constant, i.e. the same molecules entered twice upstream) -> the lowest ID is kept."""
import glob, json, sys
from pathlib import Path
src = "/path/to/KOREF/Resources/BioNano/Molecules"
out = Path(sys.argv[1])
files = sorted(glob.glob(f"{src}/exp_refineFinal1_contig*_q.cmap"))
seen = {}
n_dup = n_conflict = 0
header = []
body = out.with_suffix(".body.tmp")
with open(body, "w") as fo:
    for f in files:
        cur = None; keep = False
        with open(f) as fh:
            for line in fh:
                if line.startswith("#"):
                    if not header and (line.startswith("#h") or line.startswith("#f") or "CMAP File Version" in line or "Label Channels" in line):
                        pass
                    continue
                p = line.split("\t")
                mid = p[0].strip()
                if mid != cur:
                    cur = mid
                    sig = (p[1].strip(), p[2].strip())
                    if mid in seen:
                        n_dup += 1; keep = False
                        if seen[mid] != sig:
                            n_conflict += 1
                    else:
                        seen[mid] = sig; keep = True
                if keep:
                    fo.write(line)
with open(out, "w") as fo:
    fo.write("# CMAP File Version:\t0.1\n# Label Channels:\t1\n# Nickase Recognition Site 1:\tgctcttc\n")
    fo.write(f"# Number of Consensus Nanomaps:\t{len(seen)}\n")
    fo.write("#h CMapId\tContigLength\tNumSites\tSiteID\tLabelChannel\tPosition\tStdDev\tCoverage\tOccurrence\n")
    fo.write("#f int\tfloat\tint\tint\tint\tfloat\tfloat\tint\tint\n")
    with open(body) as fh:
        for line in fh:
            fo.write(line)
body.unlink()
# pass 2: content duplicates
from collections import defaultdict
pos = defaultdict(list); ln = {}
with open(out) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        m = p[0].strip(); ln[m] = p[1].strip()
        if p[4].strip() == "1":
            pos[m].append(p[5].strip())
groups = defaultdict(list)
for m in ln:
    groups[(ln[m], tuple(pos[m]))].append(m)
drop = {m for g in groups.values() for m in sorted(g, key=int)[1:]}
tmp = out.with_suffix(".tmp")
with open(out) as fh, open(tmp, "w") as fo:
    for line in fh:
        if line.startswith("# Number of Consensus Nanomaps"):
            fo.write(f"# Number of Consensus Nanomaps:\t{len(ln) - len(drop)}\n"); continue
        if not line.startswith("#") and line.split("\t")[0].strip() in drop:
            continue
        fo.write(line)
tmp.replace(out)
n_id_unique = len(seen)
for m in drop:
    del seen[m]
L = sum(float(v[0]) for v in seen.values())
s = {"n_q_files": len(files), "n_unique_ids": n_id_unique, "n_content_duplicates_removed": len(drop),
     "n_unique_molecules": len(seen), "n_duplicate_occurrences": n_dup,
     "n_duplicates_with_conflicting_len_or_sites": n_conflict, "total_len_Gb": round(L / 1e9, 3),
     "mean_len_kb": round(L / len(seen) / 1e3, 1)}
print(json.dumps(s, indent=2))
