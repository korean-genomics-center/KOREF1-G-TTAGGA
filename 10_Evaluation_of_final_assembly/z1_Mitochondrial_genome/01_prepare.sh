#!/bin/bash
# KOREF1 mitochondrial genome: reads (from the trio-binned CHM13 alignments), alignment to the KOREF1 sequence, variants against rCRS, haplogroup.
set -uo pipefail; cd "$(dirname "$0")/.."; R=/path/to/KOREF
ST=/path/to/conda/envs/wgbs/bin/samtools; MM=$R/Resources/Tools/minimap2/minimap2_2.29_r1283/minimap2-2.29_x64-linux/minimap2; D=$R/Results/KOREF_Assembly/Initial_Assembly/Flye/Align.Winnowmap2; T=$R/Resources/Tools/haplogrep3
zcat $R/20_Projects/P1_TTAGGA_Resource/docs/revision_R1/ZENODO_KOREF1_release/release/assembly/KOREF1_MT.fa.gz > work/mt.fa; cp $T/trees/phylotree-fu-rcrs/1.2/rcrs.fasta work/rcrs.fa
/path/to/conda/bin/python3 - <<'Q'
s = "".join(l.strip() for l in open("work/mt.fa") if l[0] != ">"); open("work/mt2.fa", "w").write(">mt2\n" + s + s + "\n")      # doubled, so that reads across the start of the circle align in one piece
Q
for t in PacBio_HiFi; do : > work/$t.fq; for b in $(/usr/bin/ls $D/Winnowmap_Align.Ref.CHM13.QRY.*$t*.triobin_?.sorted.bam); do p=$(echo $b | sed 's/.*triobin_\(.\)\.sorted.bam/\1/'); $ST view -F 0x900 -b $b chrM 2>/dev/null | $ST fastq - 2>/dev/null | awk -v p=$p 'NR%4==1{split($1,a,"/"); print $1"|"p; next} {print}' >> work/$t.fq; echo "$t $p $($ST view -c -F 0x900 $b chrM) $b" | cut -c1-260; done; done
$MM -ax map-hifi --secondary=no -t 16 work/mt2.fa work/PacBio_HiFi.fq 2>/dev/null | $ST sort -o work/hifi.bam -; for b in hifi; do $ST index work/$b.bam; done
