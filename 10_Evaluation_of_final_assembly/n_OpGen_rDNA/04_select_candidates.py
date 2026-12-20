#!/usr/bin/env python3
"""Select molecules for genome-wide (diploid) maligner_dp alignment.

Candidates = union of
  (a) molecules with an rDNA SpeI signature run (>= 2 units; 02_rdna_signature_scan.py), and
  (b) molecules with any stage-1 alignment (all 2.07 M molecules vs acrocentric p-arm windows,
      p-ter .. last array end + 2 Mb, both haplotypes) that overlaps a canonical array or lies within
      --flank-bp of it, with score_per_inner_chunk <= --max-spc (loose pre-filter).
Stage-1 alignments are only a pre-filter: a molecule's placement is decided by the genome-wide run.

Writes work/b2_gw/candidates.<part>.maps, chunked queries and the SGE task table.
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import json
from pathlib import Path

D = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/27_OpGen_rDNA_Validation")
ARRAYS = Path("/path/to/KOREF/20_Projects/P1_TTAGGA_Resource/analyses/26_OpticalMap_rDNA_Revalidation/results/tables/rdna_arrays.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--max-spc", type=float, default=7.0)
    ap.add_argument("--flank-bp", type=int, default=0, help="stage-1 alignment must come within this distance of an array")
    ap.add_argument("--chunk", type=int, default=100)
    ap.add_argument("--part", choices=["signature", "b1_extra", "acro_extra"], required=True,
                    help="signature: (a) only (run while stage 1 is still running); b1_extra: (b) minus (a); "
                         "acro_extra (addendum): any stage-1 alignment in the acrocentric windows with "
                         "score_per_inner_chunk <= --max-spc (use 5.75 = acceptance threshold, lossless), minus (a) and (b)")
    args = ap.parse_args()
    arrays = {}
    for a in csv.DictReader(open(ARRAYS), delimiter="\t"):
        c = a["chrom"] + ("_Hap1" if a["hap"] == "hap1" else "_Hap2")
        arrays.setdefault(c, []).append((int(a["start"]) - args.flank_bp, int(a["end"]) + args.flank_bp))
    sig = set()
    for r in csv.DictReader(open(D / "work/signature/molecule_rdna_runs.tsv"), delimiter="\t"):
        sig.add(r["molecule"])
    b1 = set()
    n_rec = 0
    for f in [] if args.part == "signature" else sorted(glob.glob(str(D / "work/b1_acro/aln/*.acro.aln")) + glob.glob(str(D / "work/b1_acro/aln/*.acro.aln.gz"))):
        with (gzip.open(f, "rt") if f.endswith(".gz") else open(f)) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            iq, ir, irs, ire, isc = (hdr.index(k) for k in ("query_map", "ref_map", "ref_start_bp", "ref_end_bp", "score_per_inner_chunk"))
            for line in fh:
                p = line.split("\t")
                n_rec += 1
                if float(p[isc]) > args.max_spc:
                    continue
                rs, re_ = int(p[irs]), int(p[ire])
                if args.part == "acro_extra" or any(rs < e and re_ > s for s, e in arrays.get(p[ir], [])):
                    b1.add(p[iq])
    if args.part == "signature":
        cand = sig
    elif args.part == "b1_extra":
        cand = b1 - sig
    else:
        done = set()
        for part in ("signature", "b1_extra"):
            with open(D / f"work/b2_gw/candidates.{part}.maps") as fh:
                done.update(line.split("\t", 1)[0] for line in fh)
        cand = b1 - done
    out = D / "work/b2_gw"
    (out / "split").mkdir(parents=True, exist_ok=True)
    (out / "aln").mkdir(parents=True, exist_ok=True)
    n = 0
    chunks = []
    oh = None
    with open(D / "work/molecules/opgen.all.SpeI.smooth1k.maligner.maps") as fh, open(out / f"candidates.{args.part}.maps", "w") as allh:
        for line in fh:
            if line.split("\t", 1)[0] not in cand:
                continue
            if n % args.chunk == 0:
                if oh:
                    oh.close()
                path = out / "split" / f"{args.part}_{n // args.chunk:05d}.maps"
                chunks.append(path)
                oh = open(path, "w")
            oh.write(line)
            allh.write(line)
            n += 1
    if oh:
        oh.close()
    ref = D / "work/refmap/diploid.SpeI.smooth1k.maligner.maps"
    with open(out / f"tasks.{args.part}.tsv", "w") as th:
        for p in chunks:
            th.write(f"{p}\t{ref}\t{out / 'aln' / (p.stem + '.gw.aln')}\n")
    summ = {"b1_records": n_rec, "signature_molecules": len(sig), "b1_array_hits": len(b1),
            "part": args.part, "selected": len(cand), "both": len(sig & b1), "written": n, "chunks": len(chunks),
            "max_spc": args.max_spc, "flank_bp": args.flank_bp}
    (out / f"candidates_summary.{args.part}.json").write_text(json.dumps(summ, indent=2) + "\n")
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
