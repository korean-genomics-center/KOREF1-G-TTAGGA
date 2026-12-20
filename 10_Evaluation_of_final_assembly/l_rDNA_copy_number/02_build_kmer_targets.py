#!/usr/bin/env python3
"""Build k-mer target sets for read-based rDNA copy-number estimation.

Outputs (work/kmer/):
  rdna_unit_kmers.tsv      canonical 31-mers of KY962518 with unit position, region, GC
  control_candidates.fa    random 31-mers from hap1 autosomes (one record per k-mer)
  targets_all.fa           rDNA unit (one record) + control candidates (jellyfish --if input)
Control k-mers are filtered later to those occurring exactly once in hap1 and once in hap2.
usage: 02_build_kmer_targets.py <unit.fa> <unit.gff3> <hap1.fa> <outdir> [n_control=300000]
"""
import random
import subprocess
import sys
import os

K = 31
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def canon(s):
    rc = s.translate(COMP)[::-1]
    return min(s, rc)


def read_fa(path):
    seq = []
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def regions_from_gff(gff, L):
    """Label each unit position (1-based) by 45S region."""
    lab = ["IGS"] * (L + 1)
    for line in open(gff):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        typ, s, e, attr = p[2], int(p[3]), int(p[4]), p[8]
        name = None
        if typ == "rRNA":
            if "18S" in attr:
                name = "18S"
            elif "5.8S" in attr:
                name = "5.8S"
            elif "28S" in attr:
                name = "28S"
        elif typ == "transcript":
            if "5'ETS" in attr:
                name = "5ETS"
            elif "ITS-1" in attr:
                name = "ITS1"
            elif "ITS-2" in attr:
                name = "ITS2"
            elif "3'ETS" in attr:
                name = "3ETS"
        if name:
            for i in range(s, e + 1):
                lab[i] = name
    return lab


def main():
    unit_fa, gff, hap1, out = sys.argv[1:5]
    n_ctrl = int(sys.argv[5]) if len(sys.argv) > 5 else 300000
    os.makedirs(out, exist_ok=True)
    unit = read_fa(unit_fa)
    L = len(unit)
    lab = regions_from_gff(gff, L)
    # circularise so k-mers spanning the unit junction are included
    circ = unit + unit[: K - 1]
    occ = {}
    rows = []
    for i in range(L):
        km = circ[i:i + K]
        if "N" in km:
            continue
        c = canon(km)
        occ[c] = occ.get(c, 0) + 1
        mid = i + K // 2 + 1  # 1-based centre position
        mid = (mid - 1) % L + 1
        # a k-mer is 'coding' only if it lies fully inside one rRNA gene
        r0, r1 = lab[i + 1], lab[(i + K - 1) % L + 1]
        region = r0 if r0 == r1 else "boundary"
        gc = sum(1 for x in km if x in "GC")
        rows.append((c, i + 1, mid, region, gc))
    with open(f"{out}/rdna_unit_kmers.tsv", "w") as f:
        f.write("kmer\tstart\tcentre\tregion\tgc\tocc_in_unit\n")
        for c, s, m, r, g in rows:
            f.write(f"{c}\t{s}\t{m}\t{r}\t{g}\t{occ[c]}\n")

    # random control k-mers from hap1 autosomes
    fai = [l.split("\t") for l in open(hap1 + ".fai")]
    auto = [(p[0], int(p[1])) for p in fai if p[0] not in ("chrX", "chrY", "chrM")]
    tot = sum(l for _, l in auto)
    rng = random.Random(20261130)
    regs = []
    for _ in range(n_ctrl):
        x = rng.randrange(tot)
        for name, l in auto:
            if x < l - K:
                regs.append(f"{name}:{x + 1}-{x + K}")
                break
            x -= l
    reg_file = f"{out}/control_regions.txt"
    with open(reg_file, "w") as f:
        f.write("\n".join(regs) + "\n")
    samtools = os.environ.get("SAMTOOLS", "samtools")
    res = subprocess.run([samtools, "faidx", "-n", "1000", "-r", reg_file, hap1],
                         check=True, capture_output=True, text=True).stdout
    n = 0
    seen = set()
    with open(f"{out}/control_candidates.fa", "w") as f:
        name = None
        for line in res.splitlines():
            if line.startswith(">"):
                name = line[1:]
            else:
                s = line.strip().upper()
                if len(s) != K or any(ch not in "ACGT" for ch in s):
                    continue
                c = canon(s)
                if c in seen or c in occ:
                    continue
                seen.add(c)
                f.write(f">{name}\n{c}\n")
                n += 1
    with open(f"{out}/targets_all.fa", "w") as f:
        f.write(">KY962518.1_circ\n" + circ + "\n")
        f.write(open(f"{out}/control_candidates.fa").read())
    print(f"unit_len={L} unit_kmers={len(rows)} distinct={len(occ)} controls={n}")


if __name__ == "__main__":
    main()
