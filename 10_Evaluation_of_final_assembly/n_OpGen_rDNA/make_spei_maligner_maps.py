#!/usr/bin/env python3
"""Generate Maligner map-format in-silico restriction maps from FASTA.

Maligner map format: map_id, total_length_bp, num_fragments, fragment lengths...
This implementation is Python3/stdlib-only because the Maligner bundled
`make_insilico_map` utility is Python2/BioPython-legacy in this environment.
"""
from __future__ import annotations
import argparse
import json
import re
import sys
from pathlib import Path
from typing import List, Dict, Any, Optional


def merge_small_fragments(frags: List[int], min_bp: int) -> List[int]:
    if min_bp <= 0:
        return frags
    merged: List[int] = []
    acc = 0
    for frag in frags:
        acc += frag
        if acc >= min_bp:
            merged.append(acc)
            acc = 0
    if acc:
        if merged:
            merged[-1] += acc
        else:
            merged.append(acc)
    return merged


def emit_map(out_handle, map_id: str, contig_len: int, cuts: List[int], min_sites: int, smooth_min_bp: int) -> Optional[Dict[str, Any]]:
    if contig_len <= 0:
        return None
    sites = len(cuts)
    if sites < min_sites:
        return None
    frags: List[int] = []
    last = 0
    for cut in cuts:
        if 0 < cut < contig_len and cut > last:
            frags.append(cut - last)
            last = cut
    if last < contig_len:
        frags.append(contig_len - last)
    frags = [f for f in frags if f > 0]
    raw_frag_count = len(frags)
    frags = merge_small_fragments(frags, smooth_min_bp)
    if not frags:
        return None
    total = sum(frags)
    out_handle.write("\t".join([map_id, str(total), str(len(frags)), *map(str, frags)]) + "\n")
    return {
        "map_id": map_id,
        "length_bp": total,
        "restriction_sites": sites,
        "raw_fragments": raw_frag_count,
        "fragments": len(frags),
    }


def process_fasta(args) -> Dict[str, Any]:
    motif = args.motif.upper()
    motif_len = len(motif)
    contig_re = re.compile(args.contig_regex) if args.contig_regex else None
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    summaries: List[Dict[str, Any]] = []
    current_name: Optional[str] = None
    current_len = 0
    cuts: List[int] = []
    tail = ""
    emitted = 0
    skipped_by_regex = 0
    should_process = False

    def flush(oh):
        nonlocal current_name, current_len, cuts, tail, emitted
        if current_name is None or not should_process:
            return
        info = emit_map(oh, current_name, current_len, cuts, args.min_sites, args.smooth_min_bp)
        if info:
            summaries.append(info)
            emitted += 1

    with open(args.fasta) as fh, out_path.open("w") as oh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush(oh)
                if args.max_contigs and emitted >= args.max_contigs:
                    break
                current_name = line[1:].split()[0]
                if contig_re and not contig_re.search(current_name):
                    should_process = False
                    skipped_by_regex += 1
                else:
                    should_process = True
                current_len = 0
                cuts = []
                tail = ""
                continue
            if current_name is None or not should_process:
                continue
            chunk = line.upper()
            if args.max_bases_per_contig and current_len >= args.max_bases_per_contig:
                continue
            if args.max_bases_per_contig:
                remain = args.max_bases_per_contig - current_len
                chunk = chunk[:remain]
                if not chunk:
                    continue
            old_len = current_len
            search_seq = tail + chunk
            search_origin = old_len - len(tail)
            start = 0
            while True:
                idx = search_seq.find(motif, start)
                if idx < 0:
                    break
                global_start = search_origin + idx
                # Count only motifs whose recognition window was not fully observed previously.
                if global_start + motif_len > old_len:
                    cut = global_start + args.cut_offset
                    if cut > 0 and (not cuts or cut > cuts[-1]):
                        cuts.append(cut)
                start = idx + 1
            current_len += len(chunk)
            tail = search_seq[-(motif_len - 1):] if motif_len > 1 else ""
        else:
            flush(oh)

    total_len = sum(x["length_bp"] for x in summaries)
    total_sites = sum(x["restriction_sites"] for x in summaries)
    summary = {
        "input_fasta": args.fasta,
        "output_maps": str(out_path),
        "motif": motif,
        "cut_offset": args.cut_offset,
        "smooth_min_bp": args.smooth_min_bp,
        "maps_written": len(summaries),
        "total_length_bp": total_len,
        "total_restriction_sites": total_sites,
        "mean_spacing_bp": (total_len / total_sites) if total_sites else None,
        "skipped_by_regex": skipped_by_regex,
        "maps": summaries[:50],
    }
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--motif", default="ACTAGT")
    ap.add_argument("--cut-offset", type=int, default=1, help="0-based offset from motif start; SpeI A^CTAGT => 1")
    ap.add_argument("--min-sites", type=int, default=1)
    ap.add_argument("--smooth-min-bp", type=int, default=0)
    ap.add_argument("--max-contigs", type=int, default=0, help="0 means no limit")
    ap.add_argument("--max-bases-per-contig", type=int, default=0, help="0 means no truncation")
    ap.add_argument("--contig-regex", default=None)
    ap.add_argument("--summary-json", default=None)
    args = ap.parse_args()
    summary = process_fasta(args)
    if args.summary_json:
        Path(args.summary_json).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), file=sys.stderr)


if __name__ == "__main__":
    main()
