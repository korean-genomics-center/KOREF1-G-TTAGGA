#!/usr/bin/env bash
# Position and size of the two deletions: the windows of each reference aligned to KOREF1 paternal (asm5). Output: work/deletion_windows.tsv (target hap1 window; CIGAR deletions and insertions >= 1 kb)
set -euo pipefail

R=${KOREF_ROOT:-/path/to/KOREF}; A=$(cd "$(dirname "$0")/.." && pwd); W=$A/work; MM=${MINIMAP2:-/path/to/conda/envs/ribotin/bin/minimap2}; PY=${PYTHON:-/path/to/conda/bin/python3}
$PY - "$R" "$W" <<'Q'
import glob, pysam, sys
R, W = sys.argv[1:]; fa = {"GRCh38": f"{R}/Resources/ReferenceGenome/GRCh38/GENCODE_v49/GRCh38.primary_assembly.genome.fa", "CHM13": f"{R}/Resources/ReferenceGenome/CHM13/chm13v2.0.fa"}
Z = f"{R}/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release"
for h in (1, 2): fa[f"hap{h}"] = [f for f in glob.glob(f"{Z}/assembly/**/*", recursive=True) if f.upper().endswith((".FA.GZ", ".FASTA.GZ", ".FA", ".FASTA", ".FNA.GZ")) and f"HAP{h}" in f.upper()][0]
win = {"APOBEC3": {"GRCh38": ("chr22", 38940000, 39060000), "CHM13": ("chr22", 39380000, 39560000), "hap1": ("chr22", 39150000, 39330000), "hap2": ("chr22", 37390000, 37560000)},
       "GSTM": {"GRCh38": ("chr1", 109640000, 109760000), "CHM13": ("chr1", 109670000, 109760000), "hap1": ("chr1", 109820000, 109970000), "hap2": ("chr1", 109960000, 110085000)}}
for l, d in win.items():
    for r, (c, s, e) in d.items():
        f = pysam.FastaFile(fa[r]); n = c if c in f.references else [x for x in f.references if x.split("_")[0] == c][0]
        open(f"{W}/win_{l}_{r}.fa", "w").write(f">{r}:{c}:{s}\n{f.fetch(n, s, e)}\n")
Q
: > $W/deletion_windows.tsv
for l in APOBEC3 GSTM; do for q in GRCh38 CHM13 hap2; do $MM -t 8 -cx asm5 -z 20000,2000 -r 2000,100000 --eqx $W/win_${l}_hap1.fa $W/win_${l}_$q.fa 2>/dev/null | $PY -c '
import re, sys
for l in sys.stdin:
    f = l.split("\t"); t = int(f[5].split(":")[2]); q = int(f[0].split(":")[2]); x = int(f[7]); y = int(f[2]); print("'$l'", f[0], f[4], "aln", q + int(f[2]), q + int(f[3]), t + int(f[7]), t + int(f[8]), sep="\t")
    for n, o in re.findall(r"(\d+)([=XMID])", l.split("cg:Z:")[1]):
        n = int(n)
        if o in "ID" and n >= 1000: print("'$l'", f[0], f[4], {"D": "absent_in_query", "I": "extra_in_query"}[o], q + y, q + y + (n if o == "I" else 0), t + x, t + x + (n if o == "D" else 0), n, sep="\t")
        x += n * (o in "=XMD"); y += n * (o in "=XMI")' >> $W/deletion_windows.tsv; done; done; cat $W/deletion_windows.tsv
