#!/usr/bin/env python3
"""Convert OpGen .maps fragment records to Maligner map format.

Observed OpGen input shape:
  <map_id>
      SpeI    S    30.791    7.237 ...

Fragment lengths are treated as kilobases and converted to rounded bp.
"""
from __future__ import annotations
import argparse
import json
import statistics
import sys
from pathlib import Path
from typing import List, Dict, Any, Optional, Tuple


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


def parse_opgen_records(path: str):
    pending_id: Optional[str] = None
    with open(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            fields = line.split()
            if len(fields) >= 4 and fields[0].lower().startswith("spe"):
                if pending_id is None:
                    continue
                enzyme = fields[0]
                strand_or_type = fields[1]
                vals = []
                for x in fields[2:]:
                    try:
                        vals.append(float(x))
                    except ValueError:
                        pass
                yield pending_id, enzyme, strand_or_type, vals
                pending_id = None
            else:
                pending_id = fields[0]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-records", type=int, default=0, help="0 means no limit")
    ap.add_argument("--min-fragments", type=int, default=5)
    ap.add_argument("--min-total-bp", type=int, default=0)
    ap.add_argument("--smooth-min-bp", type=int, default=0)
    ap.add_argument("--summary-json", default=None)
    args = ap.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lengths: List[int] = []
    frag_counts: List[int] = []
    written = 0
    seen = 0
    skipped = 0
    examples: List[Dict[str, Any]] = []

    with out_path.open("w") as oh:
        for map_id, enzyme, strand_or_type, vals_kb in parse_opgen_records(args.input):
            seen += 1
            if args.max_records and written >= args.max_records:
                break
            frags = [max(1, int(round(v * 1000.0))) for v in vals_kb if v > 0]
            if len(frags) < args.min_fragments:
                skipped += 1
                continue
            frags = merge_small_fragments(frags, args.smooth_min_bp)
            total = sum(frags)
            if total < args.min_total_bp:
                skipped += 1
                continue
            oh.write("\t".join([map_id, str(total), str(len(frags)), *map(str, frags)]) + "\n")
            written += 1
            lengths.append(total)
            frag_counts.append(len(frags))
            if len(examples) < 5:
                examples.append({"map_id": map_id, "length_bp": total, "fragments": len(frags), "enzyme": enzyme})

    summary = {
        "input_maps": args.input,
        "output_maps": str(out_path),
        "seen_records": seen,
        "written_records": written,
        "skipped_records": skipped,
        "smooth_min_bp": args.smooth_min_bp,
        "length_bp_total": sum(lengths),
        "length_bp_min": min(lengths) if lengths else None,
        "length_bp_max": max(lengths) if lengths else None,
        "length_bp_median": statistics.median(lengths) if lengths else None,
        "fragments_total": sum(frag_counts),
        "fragments_median": statistics.median(frag_counts) if frag_counts else None,
        "examples": examples,
    }
    if args.summary_json:
        Path(args.summary_json).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), file=sys.stderr)


if __name__ == "__main__":
    main()
