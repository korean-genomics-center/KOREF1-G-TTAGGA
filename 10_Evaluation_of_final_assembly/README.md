# Evaluation of the final assembly

Analyses behind the reported quality values, figures and tables. Several scripts keep the working number of a figure or table in their file name. The numbers in the article are:

| Script | Article |
|---|---|
| `j_Trio_hapmers/17_plot_FigureS1.py` | Figure 2 |
| `t_Restored_chromosome_ends/07_plot.py` | Figure 3 and Table 2 |
| `04_Gap_Filling/Gap_Ledger/scripts/12_plot_figure.py` (gap ledger of the 46 scaffold gaps, `run_all.sh`) | Figure 4 |
| `y_Chromosome_Y/03_plot_chrY.py` | Figure 5 |
| `s_Personal_reference/25_plot_contrast.py` (scripts 26 to 34 are independent checks) | Figure 6 |
| `z1_Mitochondrial_genome/03_plot_circle.py` | Figure 7 |
| `h_QV_comparison/03_plot_Figure2.py` | Figure 8 |
| `z3_Telomere_table/plot_telomere_table.py` | Figure 9 |
| `k_Previous_release_gaps/10_figure_S4.py` | Figure 10 |
| `z2_GCI_read_support/03_plot.py` | Figure 11 |
| `z4_Centromere_ModDotPlot/plot_moddotplot.py` | Figure 12 |
| `m_Bionano_rDNA/09_figure_S8.py` | Figure 13 |
| `p_Low_confidence_intervals/08_plot_short_arms.py` | Figure 14 |
| `u_HiC_maps/17_plot_HiC_message.py` | Figure 15 |
| `d_Known_issues_and_tools/08_plot_where_and_which_tool.py` | Figure 16 |
| `z5_VerityMap/plot_veritymap.py` | Figure 17 |
| `p_Low_confidence_intervals/07_plot_low_confidence.py` | Figure 18 |
| `e_Known_issues_track/06_plot_qv_ends_message.py` | Figure 19 |
| `v_Distal_short_arm_assignment/11_plot_distal_arms_message.py` (HG002 control in panel D: `09_hg002_validation.sh`, `10_hg002_table.py`) | Figure 20 |
| `z7_Gene_annotation_limits/04_plot_figure21.py` | Figure 21 |
| `z6_Gene_identity_transfer` (biotype of the 1,552 genes initially labelled unknown likely coding), `11_Release_tracks/10_revert_unsupported_coding.py` (248 genes returned to this label) | Gene counts of Table 5 |
| `q_Polishing_edits/05_supp_table_S11.py` | Table 3 |
| `x_Gene_completeness/01_compleasm_table.py` | Table 9 |
| `i_Assembly_comparison/04_supp_table_S8.py` | Supplementary Table 2 |
| `e_Known_issues_track/05_tables.py` | Table 10 and Supplementary Table 5 |

Figure 1 is a drawing of the sampling timeline and has no analysis script. The scripts in `s_Personal_reference` read aligned multi-omic data (RNA, 5mC and ATAC-seq on both haplotypes) that can be made from the reads in SRA with the settings given in the Methods.

Samples: KOREF-S1 is KOREF1, KOREF-S1P the father and KOREF-S1M the mother.
