# 45_GapClosing_Ledger

| field | value |
|---|---|
| project | P1 |
| status | complete; gives Figure 4A and the Methods "Gap Closing" counts of the revised article |
| last_updated | 2026-12-15 |
| inputs (read-only) | `Results/KOREF_Assembly/Assembly_Scaffolding/.../Chromosome_level_scaffolds.Assign_by_CHM13/*.with_teloboth.hap{1,2}.*.n_pseudo_telorepeat5.fasta` (scaffold that entered gap closing); `Results/KOREF_Assembly/Gapfilling/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/TGS_Gapcloser_wo_Racon_wo_RawONT/Round*`; `.../Final.Gapclosed_Assembly/*UpperCase.hap{1,2}.fasta`; `Results/KOREF_Assembly/Final_Assembly/FinalASM.KOREF_S1.Trio_Specific.hap{1,2}.Reordered.fasta`; `Results/KOREF_Assembly/Repeat_Annotation/*`; SGE job scripts in `Workspace/KOREF_Assembly/Analysis/GapFilling/sh/`; pipeline repo `/path/to/KOREF1-G-TTAGGA` |

Per-gap ledger of the gap-closing stage of KOREF1-G-TTAGGA: where each of the 46 gaps of the chromosome-scale scaffolds was,
which round and which source closed it, its sequence context, and its interval in the final assembly (Figure 4A of the article). hap1 = paternal (`chrN_Hap1`, chrY), hap2 = maternal (`chrN_Hap2`, chrX).

## Results (`results/`)

| file | content |
|---|---|
| `gap_ledger.tsv` | one row per N-run of the pre-gap-closing scaffold (46 rows: 23 hap1, 23 hap2) |
| `process_internal_gaps.tsv` | 17 gaps opened and closed inside the process (placeholders, donor-carried N). Not counted in the totals |
| `summary_by_strategy.tsv`, `summary_by_context.tsv`, `summary_by_round.tsv` | gap counts, N bp and filled bp in the final assembly, per haplotype and diploid |
| `strategy_x_context.tsv` | strategy x context cross-table (counts and filled bp) |
| `Figure_gap_closing_polishing.{png,pdf}` | Figure 4 of the article: A gap closing, B consensus QV per polishing step (`12_plot_figure.py`; B reads the polishing table of analysis 31) |
| `Figure_gap_closing.{png,pdf}` | earlier four-panel version, not used in the article |

Headline numbers (filled bp = length of the closed interval in the final assembly; 0 for joins):

| strategy class | hap1 gaps | hap1 filled bp | hap2 gaps | hap2 filled bp |
|---|---|---|---|---|
| terminal end restored by local assembly | 1 | 2,791,608 | 1 | 96,392 |
| unplaced scaffold | 7 | 2,761,353 | 6 | 492,413 |
| binned HiFi re-assembly (hifiasm) | 9 | 474,118 | 13 | 1,387,957 |
| binned HiFi re-assembly (Flye) | 2 | 705,528 | 1 | 43,383 |
| contig chaining | 4 | 610,976 | 2 | 7,899,099 |
| total | 23 | 7,343,583 | 23 | 9,919,244 |

Context (±10 kb around the closed interval): CenSat 12/15, rDNA 2/4, OtherRepeat 6/2, Unique 2/0, TeloSubtelo 1/1, SD 0/1, AcroPArm 0/0 (hap1/hap2).
Close mode: 31 gaps were filled with new sequence and 15 were joined (13 by overlap of the two contig ends, 2 abutting). Counted in the final assembly, 35 gaps carry new sequence (17,262,827 bp), because three joined gaps were chained across contigs that add sequence (hap1 chr22, hap2 chr3, hap2 chr22) and the 15q end abuts a local contig; the other 11 are overlap joins without new sequence.

Main ledger columns: `pre_start`/`pre_end` (1-based, pre-scaffold), `n_run_bp`, `round_closed` (round in which the N-run disappeared; `R1+R2` = terminal, `R8+R9` = chained), `close_mode` (filled / joined_overlap / joined_abut), `tgs_gap_value_bp` (TGS-GapCloser's new gap value: fill length, or negative overlap), `strategy_class`, `strategy_detail`, `donor`, `gapclosed_start/end` and `filled_len_gapclosed` (exact interval in the gap-closed FASTA), `final_start/end` and `filled_len_final` (1-based, `FinalASM...hapN.Reordered`; prefix `chrN_HapN` gives the diploid name in `final_seq`), `lift_status`, `flank_*` (independent flank-mapping cross-check), `context_class`, `context_window`, `frac_*` per class, `internal_gaps` (children in `process_internal_gaps.tsv`), `note`.

## How gaps were counted

1. `01_nscan.py` lists every N-run (any length ≥1) in each FASTA of the lineage (pre, every round output, gap-closed, final, diploid final).
2. `02_track_gaps.py` follows each N-run of the pre-scaffold through the rounds:
   - TGS-GapCloser rounds: from `<prefix>.orignial_scaff_infos` (gap after each contig) and `<prefix>.updated_scaff_infos`. A changed value with `ONT_FILL=` is a fill, a negative value is an overlap join, 0 is an abutting join, and an unchanged value means the gap was kept. This is cross-checked against the S/N/F segments of `<prefix>.gap_fill_detail`.
   - Manual rounds (R1, R8): the JSON config is replayed using the rules of `run_manual_scaffolding_by_config.py`.
   - At every step the list of surviving gaps (count, lengths, order) is compared with the N-run scan of the output FASTA. All 18 steps agree (`work/lineage_check.tsv`).
3. Gaps that appear during the process are listed separately:
   - 100-N placeholders between chained contigs (hap1 chr13 R1p01-05, hap1 chr22 R8p01-05, hap2 chr3 R8p01-02, hap2 chr22 R8p01-04).
   - One 20-N run carried into hap1 chr15 by an unplaced-scaffold donor in R3 (R3d01, closed in R4 with 31,983 bp).
   - For a chained gap, the original gap's ledger row spans the whole inserted chain. Its children are listed in `internal_gaps`.
4. N-runs per step, hap1: pre 23 → R1 28 → R2 22 → R3 16 → R4 8 → R5 6 → R6 5 → R7 4 → R8 (custom-PAF TGS) 1 → R8 (chain) 6 → R9 0.
   N-runs per step, hap2: pre 23 → R1 23 → R2 22 → R3 16 → R4 7 → R5 3 → R7 2 → R8 8 → R9 0.
   Sum of closed pre gaps per round = 23 per haplotype. The gap-closed FASTA, the final FASTAs and the diploid final have 0 N (`logs/10_verify.log`, all PASS).

## How intervals were lifted

- Primary lift:
  1. `07_gapclosed_coords.py` carries each gap's two anchor bases (last base of the left contig, first base of the right contig) through every later round. TGS rounds use the S segments of `gap_fill_detail`; manual rounds use config offsets. This gives the exact interval in the gap-closed FASTA. It equals the TGS fill length for every directly filled gap.
  2. `08_check_anchors.py` confirms that the 200 bp outside every interval in the gap-closed FASTA equal the original flank ends (63/63). For 26 of them the left contig had been trimmed by the overlap (1-500 bp).
  3. `06_align_gapclosed_to_final.sh` aligns the gap-closed FASTA to the final FASTA of the same haplotype (minimap2 2.31 `-x asm5 -c --cs`).
  4. `09_lift_to_final.py` projects both anchors base-by-base through the cs string (same chromosome, primary alignment).
  5. Six anchors (in 5 gaps: hap1_chr8_g02, hap1_chr7_g01, hap1_chr16_g02 both sides, hap2_chr5_g02, hap2_chr18_g02) lie in stretches that polishing rewrote and do not align. These anchors were placed from the nearest alignment block on the same side, 50 bp to 12.1 kb away (`lift_note` `approx(...)` in `work/final_intervals.tsv`), so their final ends are approximate to that distance.
- Cross-check (`flank_*` columns): 10/50/200-kb flanks of each gap from the round where the gap was last seen are mapped to the same-haplotype final FASTA (`03`, `04`). The diploid FASTA is unusable because the two haplotypes give MAPQ 0. Flanks agree within 10 bp for 25 gaps. They differ for 16 gaps, all in CenSat or SD context: 4 by 0.5-1.8 kb (junction placed inside a repeat), 12 by 6 kb to 830 kb (flank on another repeat copy). 5 gaps could not be checked this way (3 one flank only, 2 unplaced). The whole-genome lift is the one used.
- Context: `10_build_ledger.py` uses the analysis-25 classes on the final assembly. The priority order is rDNA (RepeatMasker rDNA/ cenSat `rDNA`) > CenSat (cenSat bed, includes ct) > AcroPArm (acrocentric 0 → first active HOR) > SD (BISER err<10%, merged) > TeloSubtelo (terminal 500 kb) > OtherRepeat (RepeatMasker) > Unique. The window is the closed interval ±10 kb. The class is the first in priority with ≥25% of the window, otherwise the largest share.

## How each round maps to a strategy (evidence)

Folder: `Results/KOREF_Assembly/Gapfilling/Hifiasm/KOREF_S1.ul_L100kb_QV15.Trio_Specific.default_option/TGS_Gapcloser_wo_Racon_wo_RawONT/` (= `$G`).
`Polishing/Reference_Fasta/Gapclosed_Fasta/*.UpperCase.hap{1,2}.fasta` are symlinks to `$G/Final.Gapclosed_Assembly/`, whose chromosome lengths equal the R9 `scaff_seqs` exactly (both haplotypes), so R9 is the last gap-closing step.
The lineage was read from the `--input_scaff` argument in every `*.seq_split.log`, the `--scaff`/`--reads` arguments of the SGE job scripts of the gap-closing runs, and the `path_sequence.assembly` field of the manual-scaffolding JSON configs. TGS-GapCloser binary: `Resources/Tools/TGSGapcloser/TGSGapcloser_1.2.1_Modifiy/` (modified v1.2.1).

| round (folder) | input | donor / method (evidence) | strategy class in the ledger |
|---|---|---|---|
| pre | `Assembly_Scaffolding/.../Chromosome_level_scaffolds.Assign_by_CHM13/*.with_teloboth.hapN.RagTag_with_Telomere_Assign.minimap2_latest.CHM13.n_pseudo_telorepeat5.fasta` | input named in `Round1.Manual_Scaff/HapN/scaffolding_config.json` | - |
| R1 `Round1.Manual_Scaff` | pre | `run_manual_scaffolding_by_config.py` + `scaffolding_config.json`: hap1 chr13 p-arm replaced by 6 contigs of the local hifiasm assembly `Initial_Assembly/Hifiasm/Local_Assembly/HiFi/Hap1/chr13_1_5000000...p_ctg.fasta`, joined by 100-N placeholders; hap2 chr15 q-end extended with local contig `ptg000001l` 1-95,776 (`.../Hap2/chr15_94775221...p_ctg.fasta`) after a 100-N placeholder; contig-end trims at hap1 chr2, chr10, chr17 and hap2 chr2, chr21 (gaps kept) | part of "terminal end restored by local assembly" |
| R2 `Round2.LocalASM` | R1 | TGS-GapCloser, `--reads` = the same two local assemblies (`fill.log` line 1); closes only the chr13p / chr15q junctions | terminal end restored by local assembly |
| R3 `Round3.Unplaced_Scf` | R2 | TGS-GapCloser, `--reads` = `...hapN.RagTag_with_Telomere_Assign.minimap2_latest.CHM13.unplaced.fasta` (RagTag unplaced scaffolds of the same haplotype), `-x asm5`, min_idy 0.9 | unplaced scaffold |
| R4 `Round4.Hifiasm_Hifi_Bin` | R3 | `--reads` = hifiasm assembly of parental-bin HiFi, `...triobin_{p,m}.haploid.l0.asm.bp.p_ctg.qv50.hamming0.05.fasta` | binned HiFi re-assembly (hifiasm) |
| R5 `Round5.Hifiasm_Hifi_Bin0` | R4 | `--reads` = hifiasm of parental + unclassified HiFi (`HiFi.Filter_L1000_QV20.with_0/...triobin_{p,m}_0...p_ctg.qv50.hamming0.05.fasta`) | binned HiFi re-assembly (hifiasm) |
| R6 `Round6.Flye_Hifi_Bin` | R5 | `--reads` = Flye of parental-bin HiFi, `assembly.qv50.hamming0.05.fasta`. hap2 R6 was run but closed nothing and was not used: hap2 R7 reads the R5 output (its files are named `hap2.Round5....Flye_Hifi_Bin0`) | binned HiFi re-assembly (Flye) |
| R7 `Round7.Flye_Hifi_Bin0` | R6 (hap1) / R5 (hap2) | `--reads` = Flye of parental + unclassified HiFi, `assembly.qv50.hamming0.05.fasta` | binned HiFi re-assembly (Flye) |
| R8 `Round8.Manual_Scaff` | R7 | contig-to-contig alignment graph (`Prealignment/Align.Original_Contig`, `Prealignment/Align_Graph/Alignment_Graph.stats_of_contigs_joining_gap.*`); path search = `get_shortest_contig_paths_from_specific_contig_with_single_direction()` in `04_Gap_Filling/Manual_Scaffolding/check_contig_overlap_elongation.py` (heapq Dijkstra, unit edge weight, i.e. fewest contigs). hap1: 3 gaps bridged by one contig each, given to TGS-GapCloser as a custom PAF (`TGSGapcloser_with_custom_paf/`, `make_custom_paf_fasta_for_manual_scaffolding.py`, job `...hap1.R8.Manual_Scaffold.1756604092.sh`), then chr22 chained with `Manual_Scaffolding/scaffolding_config.json`; hap2: chr3 and chr22 chained with `Round8.Manual_Scaff/Hap2/scaffolding_config.json`. Chained contigs are separated by `'N'*100` placeholders (code) | contig chaining |
| R9 `Round9.HiFi_trio` | R8 | TGS-GapCloser with trio-binned HiFi reads `Input_Filtering/PacBio/Parental_Split/...triobin_{p,m}.fasta`; hap1 `-x lr:hq -w 5 -e 0`, `--min_idy_hard 0.97 --min_alignratio_hard 0.97` (job `...hap1.R9...lrhqw5e0Pc.1756776056.sh`); hap2 `-x map-hifi`, `--min_idy_hard 0.98 --min_alignratio_hard 0.98` (job `...hap2.R9...maphifiPc.1755962589.sh`). Only the R8 placeholders and the chained junctions were open | contig chaining (second step) |

Side trials that do not feed the lineage (summarised in `work/side_trials.tsv`): `Round2.Unplaced_Scaffolds` (both haplotypes, min_idy 0.8; superseded by R2 LocalASM → R3), `Round6.Flye_Hifi_Bin/Hap2` (0 gaps closed), `Round8.Hifiasm_Hifi_Bin_a` and `Round8.Hifiasm_Hifi_Bin0_a` (hap1, hifiasm a_ctg donors, 0 closed), `Round9.HiFi_trio/Backup/*` (earlier R9 attempts). The sibling folders `TGS_Gapcloser/` and `TGS_Gapcloser_wo_Racon/` hold earlier attempts with a different round order (up to Round18); nothing in the final lineage reads from them. The tar.gz was only listed.

## Notes on the gap-closing record

The Methods ("Gap Closing", second paragraph) were rewritten from this ledger in the revision. Points that the ledger makes explicit:

1. Sources of the closing sequence, by round: R1-R2 the local hifiasm assemblies of the two terminal ends; R3 the unplaced scaffolds of the same haplotype from the scaffolding step (13 of 46 gaps, 3.25 Mb); R4-R5 hifiasm and R6-R7 Flye re-assemblies of haplotype-binned HiFi reads, without and with the unclassified reads; R8 contig chaining; R9 trio-binned HiFi reads.
2. Two hap1 R8 single-contig bridges came from a Flye assembly of haplotype-binned ONT reads (`Flye_Binned_ONT`, contig_603 for chr2 and contig_1389 for chr8_g02).
3. hap1 R8 donor contigs were read from the unfiltered assembly files, hap2 R8 from the `qv50.hamming0.05` files. `05_check_donor_filters.sh` shows that every hap1 R8 HiFi donor contig is also in the filtered set (`work/donor_filter_check.tsv`). For the two ONT contigs only the ONT QV>50 set exists to check.
4. "Contig chaining" in R8 covers two operations:
   - hap1: 3 gaps bridged by a single contig through TGS-GapCloser with a custom PAF, with no placeholders and no R9 step.
   - hap1 chr22, hap2 chr3, hap2 chr22: multi-contig shortest-path chains with 100-N placeholders, closed in R9.
   R9 closed only those placeholders and chain junctions; no original gap was closed directly by trio-binned HiFi reads.
5. R9 thresholds differ by haplotype: hap1 `-x lr:hq`, identity and alignment ratio 0.97; hap2 `-x map-hifi`, 0.98. Donor filters in R4-R7 are `qv > 50` and `hamming_error < 0.05`.
6. The two terminal ends are N-gaps of the pre-scaffold (30-bp pseudo-telomere + 100 N), not separate additions:
   - hap1 chr13 p: R1 replaced it with six local contigs plus 100-N placeholders, and R2 closed them.
   - hap2 chr15 q: R1 added local contig ptg000001l (1-95,776) after a 100-N gap, and R2 joined it (abut).
   In the ledger they are the class "terminal end restored by local assembly".
7. hap1 chr13 terminal interval: chr13_Hap1:1-2,791,608; the draft contig starts at 2,791,609 (checked by sequence). The fill between local contig 6 and the draft is 15.5 kb (2,776,067-2,791,608 in the final assembly; 15,546 bp in TGS R2). Analysis 43 and Table 2 of the article use the same boundary. hap2 chr15: 96,614,557-96,710,948.
8. Filled lengths in the final assembly differ from the TGS fill length where polishing edited inside the filled interval. Examples:
   - hap2_chr16_g01: 59,863 → 189,182 bp (two insertions of 40 and 78 kb)
   - hap1_chr15_g01: 325,040 → 240,539 (84.5-kb deletion)
   - hap2_chr5_g02: 72,040 → ~94,280
   - hap2_chr22 chain: 7,887,314 → 7,835,457
   - hap2_chr22_R8p01: a 0-bp join where polishing inserted 402 bp
   Both lengths are in the ledger (`filled_len_gapclosed`, `filled_len_final`).
9. hap1 R1 trimmed contig ends next to three kept gaps (chr2_g01 1,406 bp; chr10_g02 17 bp; chr17_g03 33 bp), and hap2 R1 next to two (chr2_g01 10 bp; chr21_g01 10 bp) (`note` column).

## Caveats

- `n_run_bp` is the placeholder size in the pre-scaffold, not an estimate of missing sequence. 28 are 100 or 20 N, 1 is 823 N and 17 are >1 kb size-estimated gaps (e.g. 2.49 Mb hap1 chr10, 863 kb hap2 chr15_g03, 700 kb hap1 chr16_g01).
- A join (overlap/abut) has a 0-bp interval. Its context is taken from the ±10 kb window around the junction.
- `strategy_x_context.tsv` counts each original gap once. A chained gap's sequence is counted under the original gap only.
- The context classes depend on the final-assembly annotation (Repeat_Annotation). A filled interval that is mostly satellite but <25% rDNA is CenSat, and so on.

## Re-run order

`scripts/run_all.sh` runs every step in this order and writes one log per step to `logs/`:
`01_run_nscan.sh` → `02_track_gaps.py` → `04_map_flanks.sh` (calls `03_extract_flanks.py`) → `05_check_donor_filters.sh` → `06_align_gapclosed_to_final.sh` → `07_gapclosed_coords.py` → `08_check_anchors.py` → `09_lift_to_final.py` → `10_build_ledger.py` → `11_verify.py` → `12_plot_figure.py`.
Requirements: Python 3 with matplotlib, minimap2 and samtools. Input paths are relative to `KOREF_ROOT` (the project folder holding `Results/`); set `KOREF_ROOT`, `PY`, `MINIMAP2` and `SAMTOOLS` to override the defaults in `scripts/00_config.sh`. Nothing is written outside this folder; no index files are created next to Results FASTAs.
`work/` keeps intermediates: `gap_events.tsv`, `gaps_tracked.tsv`, `gap_positions_by_step.tsv`, `lineage_check.tsv`, `side_trials.tsv`, `round_commands.txt`, `gapclosed_intervals.tsv`, `anchor_check.tsv`, `final_intervals.tsv`, `donor_filter_check.tsv`, `flanks/`, `liftover/`, `nscan/`.

