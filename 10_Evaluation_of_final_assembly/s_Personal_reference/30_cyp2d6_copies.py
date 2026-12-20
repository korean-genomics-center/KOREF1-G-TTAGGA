"""How many CYP2D6 copies does the paternal haplotype have? (1) ONT and HiFi reads that span both copies and unique flanks: insertions or deletions >= 2 kb; CYP2D6 units counted inside each read; (2) Illumina depth of GC-matched single-copy sequence nearby."""
import collections, subprocess, sys
from pathlib import Path
import numpy as np, pysam
A = Path(__file__).resolve().parents[1]; W = A / "work/verify"; N = A.parent / "06_NucFlag_Minimap2Secphase_HapChr46_Evaluation/corrected_bam"; MM = "/path/to/conda/envs/ribotin/bin/minimap2"; ZF = A.parents[1] / "docs/revision_R1/ZENODO_KOREF1_release/release/assembly"
gene = pysam.FastaFile(str(ZF / "KOREF1_HAP1.fa.gz")).fetch("chr22", 42376264, 42380576).upper(); (W / "cyp_unit.fa").write_text(">CYP2D6\n" + gene + "\n")
for pl in ("ONT", "HiFi"):
    b = pysam.AlignmentFile(str(next((N / f"{pl}_minimap2_lrhqae_secphase").glob("*.primary.bam"))))
    for c, s, e, nm in (("chr22_Hap1", 42374000, 42396500, "paternal, both copies"), ("chr22_Hap2", 40583500, 40592500, "maternal copy")):
        n = big = 0; q = []
        for r in b.fetch(c, s, e):
            if r.flag & 0x900 or r.reference_start > s or r.reference_end < e: continue
            n += 1; p = r.reference_start; hit = []
            for o, l in r.cigartuples:
                if o in (1, 2) and l >= 2000 and s - 20000 < p < e + 20000: hit.append(("I" if o == 1 else "D", l, p))
                if o in (0, 2, 3, 7, 8): p += l
            big += bool(hit); m = {y: x for x, y in r.get_aligned_pairs(matches_only=True) if s - 3000 <= y <= e + 3000}; ks = sorted(m)
            if r.query_sequence: q.append((r.query_name, r.query_sequence[m[ks[0]]:m[ks[-1]]]))
            if hit: print("   ", pl, nm, r.query_name[:12], r.mapping_quality, hit)
        f = W / "cyp_reads.fa"; f.write_text("".join(f">{a}\n{x}\n" for a, x in q)); C = collections.Counter(dict.fromkeys([a for a, _ in q], 0))
        for l in subprocess.run([MM, "-x", "map-ont", "-c", "-N", "20", "-p", "0.2", str(f), str(W / "cyp_unit.fa")], capture_output=True, text=True).stdout.splitlines():
            x = l.split("\t")
            if int(x[3]) - int(x[2]) > 3900 and int(x[9]) / int(x[10]) > (.93 if pl == "ONT" else .97): C[x[5]] += 1
        print(pl, nm, "spanning reads", n, "with an event >= 2 kb", big, "units per read", dict(collections.Counter(C.values())))
