# Figures

Main figures of the article as vector PDF and PNG, with the script that draws each one. Scripts without a top-level folder are in [`10_Evaluation_of_final_assembly`](../10_Evaluation_of_final_assembly). The legends are in the article.

| Figure | Title | Files | Script |
|---|---|---|---|
| 1 | Longitudinal multi-omic data from a single individual, 2012–2024, with clinical records from 2005 | [PDF](Figure_01.pdf) · [PNG](Figure_01.png) | Drawing of the sampling timeline, no analysis script |
| 2 | HiFi read k-mer spectrum and trio hap-mer inheritance | [PDF](Figure_02.pdf) · [PNG](Figure_02.png) | `j_Trio_hapmers/17_plot_FigureS1.py` |
| 3 | Restoration of the missing ends of paternal chromosome 13p and maternal chromosome 15q | [PDF](Figure_03.pdf) · [PNG](Figure_03.png) | `t_Restored_chromosome_ends/07_plot.py` |
| 4 | Gap closing and polishing of the assembly | [PDF](Figure_04.pdf) · [PNG](Figure_04.png) | `04_Gap_Filling/Gap_Ledger/scripts/12_plot_figure.py` (gap ledger of the 46 scaffold gaps, `run_all.sh`) |
| 5 | Chromosome Y of KOREF1 and three other telomere-to-telomere assemblies | [PDF](Figure_05.pdf) · [PNG](Figure_05.png) | `y_Chromosome_Y/03_plot_chrY.py` |
| 6 | Demonstrative examples of what KOREF1 data lose on a standard genome | [PDF](Figure_06.pdf) · [PNG](Figure_06.png) | `s_Personal_reference/25_plot_contrast.py` (scripts 26 to 34 are independent checks) |
| 7 | Circular map of the KOREF1 mitochondrial genome | [PDF](Figure_07.pdf) · [PNG](Figure_07.png) | `z1_Mitochondrial_genome/03_plot_circle.py` |
| 8 | Continuity, structural integrity, and base accuracy of the KOREF1-G-TTAGGA assembly | [PDF](Figure_08.pdf) · [PNG](Figure_08.png) | `h_QV_comparison/03_plot_Figure2.py` |
| 9 | Telomeric repeat array at every chromosome end | [PDF](Figure_09.pdf) · [PNG](Figure_09.png) | `z3_Telomere_table/plot_telomere_table.py` |
| 10 | Comparison of KOREF1-G-TTAGGA with the previous KOREF assembly (KOREF-S1 v2.1) | [PDF](Figure_10.pdf) · [PNG](Figure_10.png) | `k_Previous_release_gaps/10_figure_S4.py` |
| 11 | HiFi and ONT reads close different breaks in continuity | [PDF](Figure_11.pdf) · [PNG](Figure_11.png) | `z2_GCI_read_support/03_plot.py` |
| 12 | Centromere and satellite organization of KOREF1-G-TTAGGA relative to T2T-CHM13 | [PDF](Figure_12.pdf) · [PNG](Figure_12.png) | `z4_Centromere_ModDotPlot/plot_moddotplot.py` |
| 13 | Optical-map and long-read support of ribosomal DNA (rDNA) arrays | [PDF](Figure_13.pdf) · [PNG](Figure_13.png) | `m_Bionano_rDNA/09_figure_S8.py` |
| 14 | Uniquely placed reads support the sequence distal to the rDNA on eight of the ten acrocentric short arms | [PDF](Figure_14.pdf) · [PNG](Figure_14.png) | `p_Low_confidence_intervals/08_plot_short_arms.py` |
| 15 | Hi-C contacts of both haplotypes | [PDF](Figure_15.pdf) · [PNG](Figure_15.png) | `u_HiC_maps/17_plot_HiC_message.py` |
| 16 | Known issues of KOREF1-G-TTAGGA and the sequence that each evaluation tool flags | [PDF](Figure_16.pdf) · [PNG](Figure_16.png) | `d_Known_issues_and_tools/08_plot_where_and_which_tool.py` |
| 17 | Satellite-array validation by rare k-mer mapping (VerityMap) | [PDF](Figure_17.pdf) · [PNG](Figure_17.png) | `z5_VerityMap/plot_veritymap.py` |
| 18 | Near-identical sequence (paternal chromosomes 13 and 15) or scarce reads (paternal chromosome 22) define the three low-confidence intervals | [PDF](Figure_18.pdf) · [PNG](Figure_18.png) | `p_Low_confidence_intervals/07_plot_low_confidence.py` |
| 19 | Location of k-mers without read support and their effect on consensus quality | [PDF](Figure_19.pdf) · [PNG](Figure_19.png) | `e_Known_issues_track/06_plot_qv_ends_message.py` |
| 20 | Sequence similarity and Hi-C contacts of the distal acrocentric short arms | [PDF](Figure_20.pdf) · [PNG](Figure_20.png) | `v_Distal_short_arm_assignment/11_plot_distal_arms_message.py` (HG002 control in panel D: `09_hg002_validation.sh`, `10_hg002_table.py`) |
| 21 | Most genes initially labelled unknown likely coding lie at genes that T2T-CHM13 and GRCh38 already annotate | [PDF](Figure_21.pdf) · [PNG](Figure_21.png) | `z7_Gene_annotation_limits/04_plot_figure21.py` |
