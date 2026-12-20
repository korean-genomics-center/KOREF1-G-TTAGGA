#!/bin/bash
# Is each R8 donor contig of hap1 (taken from unfiltered assemblies) present in the QV>50 / Hamming<0.05 filtered set?
exec </dev/null
source "$(dirname "$0")/00_config.sh"
IA=$KA/Initial_Assembly
out=$L/work/donor_filter_check.tsv
echo -e "donor_contig\tused_for\tunfiltered_assembly\tfiltered_file_checked\tpresent_in_filtered" > $out
check() { # contig use unfiltered filtered
  if [ -s "$4" ]; then n=$(grep -c -m1 -E "^>$1( |$)" "$4"); else n="file_missing"; fi
  echo -e "$1\t$2\t$3\t$4\t$n" >> $out
}
F1=$IA/Flye/KOREF_S1.Binned_Input/ONT_UL.Filter_L50kb_QV20_Q30Perc80/Hap1
check contig_603 "hap1 chr2 R8 bridge" $F1/assembly.fasta $F1/assembly.qv50.fasta &
check contig_1389 "hap1 chr8 R8 bridge" $F1/assembly.fasta $F1/assembly.qv50.fasta &
F2=$IA/Flye/KOREF_S1.Binned_Input/HiFi.Filter_L1000_QV20.with_0/Hap1
check contig_11070 "hap1 chr7 R8 bridge" $F2/assembly.fasta $F2/assembly.qv50.hamming0.05.fasta &
H1=$IA/Hifiasm/KOREF_S1.Binned_Input/HiFi.Filter_L1000_QV20/Hap1/KOREF_S1.Binned_Assembly.hifi_L1000_QV20.triobin_p.haploid.l0.asm.bp.p_ctg
for c in ptg007431l ptg002546l ptg013936l; do check $c "hap1 chr22 R8 chain" $H1.fasta $H1.qv50.hamming0.05.fasta & done
F3=$IA/Flye/KOREF_S1.Binned_Input/HiFi.Filter_L1000_QV20/Hap1
check contig_68 "hap1 chr22 R8 chain" $F3/assembly.fasta $F3/assembly.qv50.hamming0.05.fasta &
H2=$IA/Hifiasm/KOREF_S1.Binned_Input/HiFi.Filter_L1000_QV20.with_0/Hap1/KOREF_S1.Binned_Assembly.hifi_L1000_QV20.triobin_p_0.haploid.l0.asm.bp.a_ctg
check atg006009l "hap1 chr22 R8 chain" $H2.fasta $H2.qv50.hamming0.05.fasta &
wait
sed -i "s#$R#\$R#g" $out
