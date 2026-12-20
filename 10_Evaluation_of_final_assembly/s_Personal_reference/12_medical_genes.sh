#!/bin/bash
# KOREF1 in 5-kb tiles on GRCh38 (primary) and CHM13, and MANE transcripts on four assemblies (copy number).
set -euo pipefail
A=$(cd "$(dirname "$0")/.." && pwd); R=$(cd $A/../../../.. && pwd); Z=$R/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly
MM=/path/to/conda/envs/ribotin/bin/minimap2; PY=/path/to/conda/bin/python3; W=$A/work/medical; mkdir -p $W
G38=$R/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa; C13=$R/Resources/ReferenceGenome/CHM13/chm13v2.0.fa.gz
echo "GRCh38 $G38"; [ -s "$G38" ]
$PY - "$Z" "$W" "$R" "$G38" <<'P'
import sys, gzip, re, collections, pysam
Z, W, R, G = sys.argv[1:]
with open(W + "/tiles.fa", "w") as o:
    for h in (1, 2):
        f = pysam.FastaFile(f"{Z}/KOREF1_HAP{h}.fa.gz")
        for c in f.references:
            if not re.fullmatch(r"chr(\d+|X|Y)", c): continue
            s = f.fetch(c)
            for i in range(0, len(s) - 2500, 5000): o.write(f">h{h}|{c}|{i}\n{s[i:i + 5000]}\n")
E = collections.defaultdict(list); info = {}
for l in gzip.open(R + "/Resources/ReferenceGenome/GRCh38/GENCODE_v49/gencode.v49.chr_patch_hapl_scaff.annotation.gff3.gz", "rt"):
    x = l.split("\t")
    if len(x) < 9 or x[2] != "exon" or "MANE_Select" not in x[8] or not re.fullmatch(r"chr(\d+|X|Y)", x[0]): continue
    t = re.search("transcript_id=([^;]+)", x[8])[1]; E[t].append((int(x[3]) - 1, int(x[4]))); info[t] = (re.search("gene_name=([^;]+)", x[8])[1], x[0], x[6])
f = pysam.FastaFile(G); K = str.maketrans("ACGTacgtN", "TGCAtgcaN")
with open(W + "/mane.fa", "w") as o, open(W + "/mane.tsv", "w") as p:
    for t, e in E.items():
        g, c, s = info[t]; q = "".join(f.fetch(c, a, b) for a, b in sorted(e)).upper(); q = q if s == "+" else q.translate(K)[::-1]; o.write(f">{g}|{t}\n{q}\n"); p.write(f"{g}\t{t}\t{c}\t{min(a for a, _ in e)}\t{max(b for _, b in e)}\t{s}\t{len(q)}\n")
print("MANE", len(E))
P
$MM -x map-hifi -c --secondary=no -t 150 $G38 $W/tiles.fa > $W/tiles.grch38.paf 2> $W/t1.log &
$MM -x map-hifi -c --secondary=no -t 150 $C13 $W/tiles.fa > $W/tiles.chm13.paf 2> $W/t2.log &
for x in "grch38 $G38" "chm13 $C13" "hap1 $Z/KOREF1_HAP1.fa.gz" "hap2 $Z/KOREF1_HAP2.fa.gz"; do set -- $x; $MM -x splice:hq -c -uf -N 60 -p 0.5 -t 20 $2 $W/mane.fa > $W/mane.$1.paf 2> $W/m_$1.log & done
wait; echo DONE
