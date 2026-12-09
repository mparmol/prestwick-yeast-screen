# Prestwick yeast screen - raw data, code and results (version 1.2.0; second revision for PLOS ONE, PONE-D-26-39244)

This version accompanies the second revision of the article *Calibrating hit calling in 96-well kinetic growth screens:
a re-analysis of a yeast drug-library screen with positional correction and replicate-level inference* (Parras-Moltó and García-Ríos).
Code: https://github.com/mparmol/prestwick-yeast-screen . Licence: data CC BY 4.0; code MIT; the ChEMBL extract in external_data/ is CC BY-SA 3.0 (ChEMBL).

## raw_OD600/
Unmodified OD600 readings of the 60 distinct plate-runs of the screen (581,760 readings; 96 wells x 101 hourly readings, 0-100 h).
One CSV per plate-run: column `hours` (instrument timestamps) followed by 96 well columns named `<layout>.<replicate letter>.<well index>` (well index 1-96 in reading order A1, A2, ..., H12).
Layouts 1, 5 and 18 have four plate-runs; the others three. `filename_mapping.csv` gives the laboratory file of origin, the file used by the first analysis and whether each run was used in the first and in the revised analysis.
`duplicate_file/` holds a laboratory file that contains exactly the readings of plate 1 run 1 rotated by 180 degrees (well j = well 97 - j); it is not an independent run and is not analysed.
Together: 61 files (60 plate-runs and the duplicate).

## design/plate_map.csv
Layout, well index, row, column, Prestwick position code and compound for every well. Columns 1 and 12 hold the 16 controls (0.1% DMSO). The listing error for layout 10 (ebselen assigned to well C1) is corrected to the position code (B11).

## code/revision/
Scripts of the revised analysis (R 4.4.3; Python 3.12 for 17a, 17b and the reference checks): 00_build_dataset.R, 00_from_deposit.R, 01_well_auc.R, 02_primary_analysis.R, 03_legacy_and_pvalues.R, 04_qc_variance_benchmark.R, 05_known_actives.R, 06_simulation.R, 07_spikein.R, 08_bayes_full_library.R, 08b_bayes_decision_convergence.R, 09_kinetics_fpca.R, 10_figures_main.R, 11_figures_SI.R, 12_tables.R, 13_key_numbers.R, 14_real_calls_by_method.R, 15_build_deposit.R, 16_extra_numbers.R, 17_R2_robustness.R, 17a_fetch_chembl.py, 17b_match_chembl.py, 17c_external_reference.R, 18_figures_R2.R, check_refs.py, check_refs_R2.py, check_refs2.py, fig_style.R, functions.R.
To reproduce from this deposit: in an empty working directory, copy code/revision/ to Continuacion_2026/Revision_PLOSONE/R/, run
`Rscript Continuacion_2026/Revision_PLOSONE/R/00_from_deposit.R <path of this deposit>` (it replaces 00_build_dataset.R, which reads the laboratory xlsx files),
then 01-05, 06_simulation.R main 1000, 06_simulation.R grid 100, 07_spikein.R 40, 08, 08b, 09, 13, 14, 17_R2_robustness.R, 17c_external_reference.R (17a/17b re-download and match ChEMBL; the extract used is in external_data/), 12, 16, 10, 11, 18 and 15.
`functions.R` holds shared functions and `fig_style.R` the figure style.

## code/manuscript_build/
`build_docs.py` fills every number of the manuscript from the result tables (no manual transcription), numbers the references and writes the Word files; `refs.py` is the reference list, checked against Crossref with code/revision/check_refs_R2.py.

## first_analysis_outputs/
Result files of the first analysis (per-well control AUC, per-compound ANOVA and mixed-model statistics), used only to check that the re-implementation in 01 and 03 reproduces them.

## external_data/
ChEMBL (release 37) activities of S. cerevisiae (target CHEMBL361; MIC, MIC50, MIC80, IC50, IC80, GI50), the molecules, and their match to the library (17a_fetch_chembl.py, 17b_match_chembl.py).

## results/
Supporting tables S1-S16 of the article (xlsx, article numbering). The scripts write S1-S12 with the internal numbers of the first revision; the archive is assembled with the article numbers (internal -> article: S1->S4, S2->S5, S3->S6, S4->S7, S5->S8, S6->S9, S7->S12, S8->S1, S9->S10, S10->S3, S11->S2, S12->S11; S13-S16 unchanged; manuscript/assemble_submission.py).
`corrections_log.csv`: corrections made to the data and to the first analysis during the re-analysis. `key_numbers.txt`: every number quoted in the article, printed from the analysis outputs.

## MANIFEST.md5
md5 checksum of every file of this deposit.
