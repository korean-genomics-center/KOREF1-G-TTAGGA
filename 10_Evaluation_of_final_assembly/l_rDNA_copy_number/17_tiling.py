#!/usr/bin/env python3
"""Strict read tiling of the assembled rDNA arrays with array-unique marker k-mers (PAN027-style, Cechova et al. 2025).

mode 'markers':  17_tiling.py markers <tiling_dir> <arrays_tsv> <haploid_k31_depth>
  marker = canonical 31-mer that occurs exactly once in hap1+hap2 and lies in an array or its +/-100 kb flank.
  array-internal markers must also be solid single-copy in HiFi reads: count in [0.5, 1.6] x the rDNA-local
  single-copy depth (mode of assembly-unique internal k-mer counts, ~26 for KOREF1 HiFi k31; genome-wide is 40.5).
  Assembly-unique internal k-mers with HiFi count > 1.6 x haploid depth are 'collapsed variants' (the variant
  exists in more genomic copies than the assembly contains); their read CN is reported per array/window.
mode 'place':    17_tiling.py place <tiling_dir> <arrays_tsv> <hits_tsv> <tech> [<hapmer_existence_tsv>]
  a read is uniquely placed if >= 3 of its marker hits agree on (array, strand, offset) within a tolerance and
  these are >= 80% of all its marker hits. marker span = first..last agreeing marker (region coordinates);
  projected span = the whole read projected through the offset.
  strict tiling = union of marker spans, consecutive spans must overlap; a break is a gap between them.
  spanning read = uniquely placed read with agreeing markers in BOTH flanks, >= 20 kb outside the array on each side.
"""
import sys
import os
import statistics as st
from collections import defaultdict

K = 31
FL = 100000
COMP = str.maketrans("ACGT", "TGCA")
UNIT = 44838


def read_fa(p):
    seqs, name, buf = {}, None, []
    for l in open(p):
        if l.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = l[1:].split()[0], []
        else:
            buf.append(l.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def load_counts(p):
    d = {}
    for l in open(p):
        k, c = l.split()
        d[k] = int(c)
    return d


def arrays_meta(p):
    m = {}
    for l in list(open(p))[1:]:
        x = l.rstrip("\n").split("\t")
        m[x[0]] = dict(hap=x[1], chrom=x[2], s=int(x[3]), e=int(x[4]), L=int(x[5]))
    return m


def markers(td, arrays_tsv, h):
    meta = arrays_meta(arrays_tsv)
    regs = read_fa(f"{td}/regions.fa")
    h1 = load_counts(f"{td}/asm_hap1.counts.tsv")
    h2 = load_counts(f"{td}/asm_hap2.counts.tsv")
    hf = load_counts(f"{td}/hifi_rdna_reads.counts.tsv")
    occ = defaultdict(int)
    pos = {}
    for aid, s in regs.items():
        for i in range(len(s) - K + 1):
            km = s[i:i + K]
            if "N" in km:
                continue
            rc = km.translate(COMP)[::-1]
            c = min(km, rc)
            occ[c] += 1
            pos[c] = (aid, i, 1 if km == c else 0)
    mo = open(f"{td}/markers.tsv", "w")
    mo.write("id\tkmer\tarray_id\tregion_pos\tarray_pos\tasm_orient\tinternal\thifi_count\tread_cn\tclass\n")
    ko = open(f"{td}/markers.kplace.tsv", "w")
    stats = defaultdict(lambda: defaultdict(int))
    cnv = defaultdict(list)
    mid = 0
    for c, (aid, i, o) in pos.items():
        if occ[c] != 1 or h1.get(c, 0) + h2.get(c, 0) != 1:
            continue
        L = meta[aid]["L"]
        apos = i - FL
        internal = 0 <= apos <= L - K
        hc = hf.get(c, 0)
        rcn = hc / h
        if internal:
            stats[aid]["asm_unique_internal"] += 1
            cnv[aid].append((apos, rcn))
            if rcn < 0.5:
                cls = "internal_low_read_support"
            elif rcn <= 1.6:
                cls = "internal_solid_single_copy"
            else:
                cls = "internal_collapsed_variant"
            stats[aid][cls] += 1
        else:
            cls = "flank_unique"
            stats[aid][cls] += 1
        use = cls in ("internal_solid_single_copy", "flank_unique")
        mo.write(f"{mid}\t{c}\t{aid}\t{i}\t{apos}\t{o}\t{int(internal)}\t{hc}\t{rcn:.2f}\t{cls}\n")
        if use:
            ko.write(f"{c}\t{mid}\n")
        mid += 1
    so = open(f"{td}/marker_summary_per_array.tsv", "w")
    so.write("array_id\tarray_len_bp\tasm_unique_internal_kmers\tsolid_single_copy\tcollapsed_variant\tlow_read_support\t"
             "flank_unique\tfrac_collapsed\tmedian_read_cn_of_asm_unique_internal\tsolid_markers_per_10kb\n")
    for aid in meta:
        s = stats[aid]
        n = s["asm_unique_internal"]
        med = st.median(r for _, r in cnv[aid]) if cnv[aid] else float("nan")
        so.write(f"{aid}\t{meta[aid]['L']}\t{n}\t{s['internal_solid_single_copy']}\t{s['internal_collapsed_variant']}\t"
                 f"{s['internal_low_read_support']}\t{s['flank_unique']}\t{s['internal_collapsed_variant']/max(n,1):.3f}\t"
                 f"{med:.2f}\t{s['internal_solid_single_copy']/meta[aid]['L']*1e4:.2f}\n")
    # per-100 kb window collapse profile
    wo = open(f"{td}/collapse_kmer_cn_100kb.tsv", "w")
    wo.write("array_id\twin_start\twin_end\tasm_unique_internal\tsolid\tcollapsed\tmedian_read_cn\n")
    for aid in meta:
        L = meta[aid]["L"]
        for ws in range(0, L, 100000):
            v = [r for p, r in cnv[aid] if ws <= p < ws + 100000]
            sol = sum(0.5 <= r <= 1.6 for r in v)
            col = sum(r > 1.6 for r in v)
            wo.write(f"{aid}\t{ws}\t{min(ws+100000, L)}\t{len(v)}\t{sol}\t{col}\t"
                     f"{st.median(v) if v else float('nan'):.2f}\n")
    print("markers written:", mid)


def hap_call(p, m):
    if p >= 5 and p >= 3 * max(m, 1):
        return "pat"
    if m >= 5 and m >= 3 * max(p, 1):
        return "mat"
    return "undetermined"


def place(td, arrays_tsv, hits, tech, hapmers=None):
    """hapmers: optional meryl-lookup -existence table (pat DB first, mat DB second); reads whose trio call
    contradicts the haplotype of the array they are placed on are dropped (output suffix .hapfilt)."""
    meta = arrays_meta(arrays_tsv)
    hm = {}
    if hapmers:
        for l in open(hapmers):
            x = l.split()
            hm[x[0]] = hap_call(int(x[3]), int(x[5]))
    sfx = ".hapfilt" if hapmers else ""
    mk = {}
    for l in list(open(f"{td}/markers.tsv"))[1:]:
        x = l.rstrip("\n").split("\t")
        if x[9] in ("internal_solid_single_copy", "flank_unique"):
            mk[int(x[0])] = (x[2], int(x[4]), int(x[5]))
    placed = []
    nreads = namb = 0
    for l in open(hits):
        name, rl, n, lst = l.rstrip("\n").split("\t")
        rl = int(rl)
        nreads += 1
        grp = defaultdict(list)
        tot = 0
        for t in lst.split(","):
            m, rp, ro = t.split(":")
            m, rp, ro = int(m), int(rp), int(ro)
            if m not in mk:
                continue
            aid, ap, ao = mk[m]
            same = ro == ao
            off = ap - rp if same else ap + rp
            grp[(aid, same)].append((off, ap))
            tot += 1
        if not grp:
            continue
        key = max(grp, key=lambda k: len(grp[k]))
        v = grp[key]
        med = st.median(o for o, _ in v)
        tol = (300 + 0.01 * rl) if tech == "hifi" else (1000 + 0.03 * rl)
        inl = [(o, a) for o, a in v if abs(o - med) <= tol]
        if len(inl) < 3 or len(inl) < 0.8 * tot:
            namb += 1
            continue
        aid, same = key
        call = hm.get(name, "undetermined")
        if hapmers and call != "undetermined" and call != ("pat" if meta[aid]["hap"] == "hap1" else "mat"):
            continue
        aps = [a for _, a in inl]
        ps, pe = (med, med + rl) if same else (med - rl, med)
        placed.append(dict(read=name, rl=rl, aid=aid, strand="+" if same else "-", n=len(inl), tot=tot, hap=call,
                           ms=min(aps), me=max(aps) + K, ps=int(ps), pe=int(pe)))
    with open(f"{td}/{tech}.placed_reads{sfx}.tsv", "w") as f:
        f.write("read\tread_len\tarray_id\tstrand\tn_agree\tn_hits\tmarker_span_start\tmarker_span_end\t"
                "projected_start\tprojected_end\ttrio_call\n")
        for p in placed:
            f.write(f"{p['read']}\t{p['rl']}\t{p['aid']}\t{p['strand']}\t{p['n']}\t{p['tot']}\t{p['ms']}\t{p['me']}\t"
                    f"{p['ps']}\t{p['pe']}\t{p['hap']}\n")
    by = defaultdict(list)
    for p in placed:
        by[p["aid"]].append(p)
    so = open(f"{td}/{tech}.tiling_summary{sfx}.tsv", "w")
    so.write("array_id\tarray_len_bp\tn_uniquely_placed_reads\tn_strict_tiles\tstrict_tiling_flank_to_flank\t"
             "largest_tile_bp_inside_array\tbreaks_inside_array(start-end)\twindows100kb_zero_placed\t"
             "n_spanning_reads\tspanning_reads(read:len:strand)\tdj_anchored_max_into_bp\tpj_anchored_max_into_bp\t"
             "lower_bound_bp\n")
    wo = open(f"{td}/{tech}.tiling_windows_100kb{sfx}.tsv", "w")
    wo.write("array_id\twin_start\twin_end\tn_placed_reads_marker_span\tn_placed_reads_projected\n")
    for aid, m in meta.items():
        L = m["L"]
        ps = sorted(by[aid], key=lambda p: p["ms"])
        tiles = []
        for p in ps:
            if tiles and p["ms"] < tiles[-1][1]:
                tiles[-1][1] = max(tiles[-1][1], p["me"])
            else:
                tiles.append([p["ms"], p["me"]])
        inside = [(max(a, 0), min(b, L)) for a, b in tiles if b > 0 and a < L]
        largest = max((b - a for a, b in inside), default=0)
        f2f = any(a <= -1 and b >= L + 1 for a, b in tiles)
        breaks = []
        for (a0, b0), (a1, b1) in zip(tiles, tiles[1:]):
            if b0 < L and a1 > 0:
                breaks.append(f"{max(b0,0)}-{min(a1,L)}")
        zero = []
        for ws in range(0, L, 100000):
            we = min(ws + 100000, L)
            nm = sum(1 for p in ps if p["ms"] < we and p["me"] > ws)
            npj = sum(1 for p in ps if p["ps"] < we and p["pe"] > ws)
            wo.write(f"{aid}\t{ws}\t{we}\t{nm}\t{npj}\n")
            if nm == 0:
                zero.append(f"{ws//1000}-{we//1000}kb")
        span = [p for p in ps if p["ms"] <= -20000 and p["me"] >= L + 20000]
        dj = [min(p["me"], L) for p in ps if p["ms"] <= -20000]
        pj = [L - max(p["ms"], 0) for p in ps if p["me"] >= L + 20000]
        djm = max(dj, default=0)
        pjm = max(pj, default=0)
        lb = L if span else max(djm, pjm, largest)
        so.write(f"{aid}\t{L}\t{len(ps)}\t{len(tiles)}\t{f2f}\t{largest}\t{';'.join(breaks) if breaks else '-'}\t"
                 f"{','.join(zero) if zero else '-'}\t{len(span)}\t"
                 f"{','.join(p['read']+':'+str(p['rl'])+':'+p['strand']+':'+p['hap'] for p in span) if span else '-'}\t"
                 f"{djm}\t{pjm}\t{lb}\n")
    print(f"{tech}: reads with marker hits={nreads} ambiguous={namb} uniquely placed={len(placed)}")


if __name__ == "__main__":
    if sys.argv[1] == "markers":
        markers(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    else:
        place(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6] if len(sys.argv) > 6 else None)
