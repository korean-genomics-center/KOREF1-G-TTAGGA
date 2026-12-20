# Shared paths. Set KOREF_ROOT (project folder holding Results/), PY, MINIMAP2 and SAMTOOLS to run elsewhere; inputs are read only.
R=${KOREF_ROOT:-/path/to/KOREF}
KA=$R/Results/KOREF_Assembly
SCF=$KA/Assembly_Scaffolding/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/Chromosome_level_scaffolds.Assign_by_CHM13
G=$KA/Gapfilling/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/TGS_Gapcloser_wo_Racon_wo_RawONT
L=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PY=${PY:-/path/to/conda/bin/python3}
MM2=${MINIMAP2:-/path/to/conda/envs/ribotin/bin/minimap2}
SAM=${SAMTOOLS:-/path/to/conda/envs/ribotin/bin/samtools}
P=CuratedDraftASM.KOREF_S1.Trio_Specific
S=GapFilling.Manual_Scaff.LocalASM.Unplaced_Scf
# label <TAB> path, lineage order
fasta_list() {
cat <<EOT
hap1	pre	$SCF/CuratedDraftASM.KOREF_S1.ul_L100kb_QV15.Trio_Specific.ntLink.adjusted_telomere.with_teloboth.hap1.RagTag_with_Telomere_Assign.minimap2_latest.CHM13.n_pseudo_telorepeat5.fasta
hap1	R1	$G/Round1.Manual_Scaff/Hap1/$P.hap1.Round1.GapFilling.Manual_Scaff.fasta
hap1	R2	$G/Round2.LocalASM/Hap1/$P.hap1.Round2.GapFilling.Manual_Scaff.LocalASM.scaff_seqs
hap1	R3	$G/Round3.Unplaced_Scf/Hap1/$P.hap1.Round3.$S.scaff_seqs
hap1	R4	$G/Round4.Hifiasm_Hifi_Bin/Hap1/$P.hap1.Round4.$S.Hifiasm_Hifi_Bin.scaff_seqs
hap1	R5	$G/Round5.Hifiasm_Hifi_Bin0/Hap1/$P.hap1.Round5.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.scaff_seqs
hap1	R6	$G/Round6.Flye_Hifi_Bin/Hap1/$P.hap1.Round6.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin.scaff_seqs
hap1	R7	$G/Round7.Flye_Hifi_Bin0/Hap1/$P.hap1.Round7.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin.Flye_Hifi_Bin0.scaff_seqs
hap1	R8tgs	$G/Round8.Manual_Scaff/Hap1/TGSGapcloser_with_custom_paf/$P.hap1.Round8.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin.Flye_Hifi_Bin0.Manual_Scaff.scaff_seqs
hap1	R8	$G/Round8.Manual_Scaff/Hap1/Manual_Scaffolding/$P.hap1.Round8.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin.Flye_Hifi_Bin0.Manual_Scaff.fasta
hap1	R9	$G/Round9.HiFi_trio/Hap1/Hap1.lrhqw5e0Pc/$P.hap1.Round9.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin.Flye_Hifi_Bin0.Manual_Scaff.HiFi_trio.scaff_seqs
hap1	gapclosed	$G/Final.Gapclosed_Assembly/CuratedGapclosedASM.KOREF_S1.Trio_Specific.UpperCase.hap1.fasta
hap1	final	$KA/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap1.Reordered.fasta
hap2	pre	$SCF/CuratedDraftASM.KOREF_S1.ul_L100kb_QV15.Trio_Specific.ntLink.adjusted_telomere.with_teloboth.hap2.RagTag_with_Telomere_Assign.minimap2_latest.CHM13.n_pseudo_telorepeat5.fasta
hap2	R1	$G/Round1.Manual_Scaff/Hap2/$P.hap2.Round1.GapFilling.Manual_Scaff.fasta
hap2	R2	$G/Round2.LocalASM/Hap2/$P.hap2.Round2.GapFilling.Manual_Scaff.LocalASM.scaff_seqs
hap2	R3	$G/Round3.Unplaced_Scf/Hap2/$P.hap2.Round3.$S.scaff_seqs
hap2	R4	$G/Round4.Hifiasm_Hifi_Bin/Hap2/$P.hap2.Round4.$S.Hifiasm_Hifi_Bin.scaff_seqs
hap2	R5	$G/Round5.Hifiasm_Hifi_Bin0/Hap2/$P.hap2.Round5.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.scaff_seqs
hap2	R7	$G/Round7.Flye_Hifi_Bin0/Hap2/$P.hap2.Round5.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin0.scaff_seqs
hap2	R8	$G/Round8.Manual_Scaff/Hap2/$P.hap2.Round8.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin0.Manual_Scaff.fasta
hap2	R9	$G/Round9.HiFi_trio/Hap2/$P.hap2.Round9.$S.Hifiasm_Hifi_Bin.Hifiasm_Hifi_Bin0.Flye_Hifi_Bin0.Manual_Scaff.HiFi_trio.scaff_seqs
hap2	gapclosed	$G/Final.Gapclosed_Assembly/CuratedGapclosedASM.KOREF_S1.Trio_Specific.UpperCase.hap2.fasta
hap2	final	$KA/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap2.Reordered.fasta
dip	final	$KA/Assembly_Evaluation/Flagger_Evaluation/Diploid_Fasta/FinalASM.KOREF_S1.Trio_Specific.Diploid.Reordered.fasta
EOT
}
