## =============================================================================
## 12_tables.R  -  supporting tables (xlsx) and main-text table sources
## Files are written with the internal numbers S1-S12 of the first revision (renamed to the article numbers by
## manuscript/assemble_submission.py; mapping in manuscript/si_numbering.json) and S13-S16 for the tables added
## in the second revision (internal number = article number).
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
source("Continuacion_2026/Revision_PLOSONE/R/fig_style.R")
suppressMessages(library(writexl))
## (R2) residual "submitted" wording of upstream result files -> "first analysis" (editor, minor comment 1)
fix_txt <- function(s) {
  for (p in list(c("submitted_core18_called", "first_analysis_18_hits_called"), c("submitted_51", "first_analysis_51_runs"),
                 c("submitted_57", "selected_2024_57_runs"), c("submitted model", "model of the first analysis"),
                 c("submitted 51 runs", "51 runs of the first analysis"), c("submitted_status", "first_analysis_status"),
                 c("n_on_submitted_layouts", "n_on_first_analysis_layouts"), c("pooled_cv_submitted_runs", "pooled_cv_first_analysis_runs"),
                 c("submitted", "first-analysis")))
    s <- gsub(p[1], p[2], s, fixed = TRUE)
  s
}
fix_df <- function(d) {
  d <- as.data.frame(d, check.names = FALSE); names(d) <- fix_txt(names(d))
  for (j in seq_along(d)) if (is.character(d[[j]]) || is.factor(d[[j]])) d[[j]] <- fix_txt(as.character(d[[j]]))
  d
}
.wx <- writexl::write_xlsx
write_xlsx <- function(x, path, ...) {
  if (is.data.frame(x)) x <- list(Sheet1 = x)
  x <- lapply(x, fix_df); names(x) <- fix_txt(names(x)); .wx(x, path, ...)
}
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
SDIR <- file.path(OUT, "output/si_tables"); dir.create(SDIR, showWarnings = FALSE)
r3 <- function(d) d %>% mutate(across(where(is.numeric), ~ signif(.x, 4)))
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
inv <- read.csv(file.path(TAB, "run_inventory.csv"))
refs <- readRDS(file.path(OUT, "data/reference_sets.rds"))
leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
core18 <- setdiff(leg$unit[leg$call_legacy], c("Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid"))
note <- function(txt) data.frame(Note = txt)

## S1 Table: plate-run inventory and QC ---------------------------------------------------------
qc <- read.csv(file.path(TAB, "S_run_QC.csv"))
s1 <- inv %>% left_join(qc %>% select(-layout, -rep_num, -used_original), by = "run_id") %>%
  mutate(status = case_when(run_id == "L01_r5" ~ "Discarded: 180-degree-rotated copy of L01_r1 (identical readings)",
                            used_original ~ "Recorded; used in first and revised analyses",
                            TRUE ~ "Recorded; not used in first analysis (replicate selection, 2024); used in revised analysis")) %>%
  rename(laboratory_file = xlsx, pipeline_file_first_analysis = csv)
write_xlsx(list(S1_Table = r3(s1), Notes = note(c(
  "One row per recorded plate-run file (61 files; 60 distinct plate-runs).",
  "ctrl_*: statistics of the 16 DMSO control wells, raw AUC 0-60 h; cmpd_to_ctrl: median compound-well AUC / median control AUC;",
  "col1_to_col12: median AUC of control column 1 / column 12; ctrl_sd_corrected: SD of control AUC_rel after the revised positional correction.",
  "flag_ctrl_cv20: raw control CV > 20%; flag_corrected_sd015: corrected control SD > 0.15 (used only in a sensitivity analysis)."))),
  file.path(SDIR, "S1_Table.xlsx"))

## S2 Table: layout-level vs run-level CV -------------------------------------------------------------
write_xlsx(list(S2_Table = read.csv(file.path(TAB, "S_layout_CV.csv")), Notes = note(c(
  "pooled_cv_submitted_runs: CV of the 48 control wells of a layout pooled over the plate-runs of the first analysis (the quantity shown in Fig S1 of the original submission).",
  "median_run_cv / max_run_cv: control CV computed within each plate-run (the quantity in Table S2 of the original submission).",
  "between_run_cv_of_means: CV of the per-run control means, i.e. day-to-day differences in overall growth."))),
  file.path(SDIR, "S2_Table.xlsx"))

## S3 Table: variance components -------------------------------------------------------------------------
write_xlsx(list(Raw_AUC = read.csv(file.path(TAB, "S_variance_components_raw.csv")),
                After_normalization = read.csv(file.path(TAB, "S_variance_components_normalized.csv")),
                Notes = note(c("Raw_AUC: random-intercept models of the raw AUC 0-60 h. The model of the first analysis (Table 1 of the original submission) crossed the replicate letter with",
                               "the layout; here plate-runs are nested within layouts.",
                               "After_normalization: compound wells of the inactive bulk (2nd-98th percentile in all runs), model",
                               "y ~ 1 + (1|layout) + (1|plate-run) + (1|compound well); 'unit_f' = reproducible compound-well component."))),
           file.path(SDIR, "S3_Table.xlsx"))

## S4 Table: normalization benchmark -------------------------------------------------------------------------
write_xlsx(list(S4_Table = read.csv(file.path(TAB, "normalization_benchmark_partA.csv")), Notes = note(c(
  "r2_rowcol_median: median over plate-runs of the R2 of an additive row + column model fitted to the normalized compound wells (residual positional structure).",
  "abs_edge_interior_median: |median(edge) - median(interior)| / MAD, compound wells; abs_ctrl_cmpd_median: |median(controls) - median(compounds)| / MAD.",
  "icc, icc_lo, icc_hi: ICC(A,1) across plate-runs for compound wells of layouts with three runs, 95% bootstrap CI (500 resamples of compound wells).",
  "mock_p05_pct / mock_p01_pct: percentage of the 304 DMSO mock compounds with P < 0.05 / 0.01 under the revised moderated t-test applied to each normalization."))),
  file.path(SDIR, "S4_Table.xlsx"))

## S5 Table: simulation ---------------------------------------------------------------------------------------
if (file.exists(file.path(TAB, "simulation_summary.csv"))) {
  sm <- read.csv(file.path(TAB, "simulation_summary.csv")) %>% mutate(method_label = METHOD_LABELS[method]) %>% relocate(method_label, .after = method)
  cal <- readRDS(file.path(OUT, "data/simulation_calibration.rds"))
  write_xlsx(list(S5_Table = sm, Calibration = data.frame(
    parameter = c("plate-runs per layout", "true-hit rate", "true inhibition of hits", "run-consistent offset SD, control positions",
                  "run-consistent offset SD, compound positions", "hit jitter coefficient", "growth level, row/column effects, residuals"),
    value = c("as observed (3 or 4)", "1.3% of compound wells", "Uniform(0, 1)", sprintf("%.4f", cal$S_C_CTRL), sprintf("%.4f", cal$S_C_CMPD),
              sprintf("%.3f", cal$JIT_K), "resampled from the 60 real plate-runs")),
    Scenarios = if (file.exists(file.path(TAB, "simulation_grid_summary.csv")))
      read.csv(file.path(TAB, "simulation_grid_summary.csv")) %>% mutate(method_label = METHOD_LABELS[method]) %>%
        relocate(method_label, .after = method) else data.frame(),
    Notes = note(c(
      "First sheet: baseline scenario, 1,000 simulated screens; Scenarios: 14 scenarios, 100 screens each (see Methods).",
      "true_hits_ge20: wells with a planted inhibition of at least 20%; sensitivity: proportion of them called by the method's own rule.",
      "fdr_strict: calls on wells without a planted effect divided by all calls (empirical FDR); fdr_below20: calls on wells with a planted effect below 20% or none, divided by all calls.",
      "sens_matched_fdr05 / _fdr10: sensitivity when, in each simulated screen, units are called in order of the method's score down to the largest number of calls whose empirical FDR is at most 5% / 10%",
      "(an oracle cut-off that uses the known truth; it compares the ranking of the methods at equal FDR and cannot be applied to real data); thr_matched_fdr05_median: the corresponding score cut-off.",
      "sens_at_revised_k: sensitivity of each method's top-k units, with k equal to the number of calls of the revised procedure in the same screen.",
      "Scores: -moderated t for the revised procedure and the hybrids (ctrl_median_mt, bscore_mt, robust_z_mt: each normalization followed by the moderated t-test, BH-FDR < 0.05 and an effect of at least 20%);",
      "minus the mean score for B-score, robust z and SSMD; signed -log10 P for the analysis first applied and the single-reference-well analysis.",
      "Scenarios: hit rate 0.5-6% of compound wells; layout/run offsets multiplied by 0-2; 2, 4 or 6 plate-runs per layout; a non-additive edge effect (multiplicative loss of growth decaying with distance to the plate edge,",
      "amplitude drawn per run from Uniform(0, 0.3)); the shared well-position bias permuted across positions and doubled."))),
    file.path(SDIR, "S5_Table.xlsx"))
}

## S6 Table: spike-in --------------------------------------------------------------------------------------------
if (file.exists(file.path(TAB, "spikein_summary.csv"))) {
  write_xlsx(list(Summary = read.csv(file.path(TAB, "spikein_summary.csv")),
                  Sensitivity_by_effect = read.csv(file.path(TAB, "spikein_sensitivity_by_effect.csv")),
                  Notes = note(c("20 background compound units spiked per iteration; 40 iterations per effect type.",
                                 "stat: per-well statistic; method 'revised_FDR' = revised normalization and moderated t-test, call at FDR < 0.05;",
                                 "other methods use AUC 0-60 h with their own calling rule; bg_calls: calls among un-spiked background units."))),
             file.path(SDIR, "S6_Table.xlsx"))
}

## S7 Table: statistics on the real data ----------------------------------------------------------------------------
write_xlsx(list(S7_Table = read.csv(file.path(TAB, "statistics_vs_reference.csv")) %>% select(-icc_note)),
           file.path(SDIR, "S7_Table.xlsx"))

## S8 Table: full results ----------------------------------------------------------------------------------------------
cmp <- read.csv(file.path(TAB, "primary_compound_results.csv"))
bay <- if (file.exists(file.path(TAB, "bayes_full_units.csv"))) read.csv(file.path(TAB, "bayes_full_units.csv")) else NULL
full <- prim %>% select(unit, unit_type, layout, position, row, col, compound, n_rep, mean_rel, t, p, fdr, fdr_embedded, call, call_dir) %>%
  left_join(cmp %>% select(unit, rel_by_run, sd_rel, od0_excess, od0_z, optical_flag), by = "unit") %>%
  mutate(reference_set = case_when(compound %in% refs$R1 ~ "R1", compound %in% refs$R2 ~ "R2", TRUE ~ ""),
         first_analysis_hit = compound %in% core18 & unit_type == "compound")
if (!is.null(bay)) full <- full %>% left_join(bay %>% select(unit, post_mean, lo95, hi95, p_inhib20, bayes_call), by = "unit")
R2 <- readRDS(file.path(OUT, "data/r2_robustness.rds"))
full <- full %>%
  left_join(R2$flags %>% select(unit, early_excess_max, early_runs, flag_early, decline_max, decline_runs, flag_decline,
                                artefact_flag_any = any_flag, position_dependent), by = "unit") %>%
  left_join(R2$loo %>% select(unit, mean_rel_loo = mean_rel, p_loo = p, fdr_loo = fdr, call_loo = call), by = "unit") %>%
  left_join(R2$dmso %>% select(unit, p_vs_dmso = p, fdr_vs_dmso = fdr, call_vs_dmso = call), by = "unit") %>%
  left_join(R2$win %>% select(unit, mean_rel_100 = mean_rel_100, fdr_100 = fdr_100, call_100 = call_100), by = "unit")
write_xlsx(list(S8_Table = r3(full %>% arrange(unit_type, p)), Notes = note(c(
  "One row per test unit: 1,520 compound wells (layout x position) and 304 DMSO mock compounds (control positions).",
  "mean_rel: mean revised AUC_rel over plate-runs (1 = no effect, i.e. the plate centre); rel_by_run: AUC_rel in each plate-run in order of replicate number;",
  "t, p: moderated one-sample t-test of AUC_rel - 1; fdr: BH over compound units (or, for mock units, over mock units); fdr_embedded: BH over all 1,824 units;",
  "call: fdr < 0.05 and |mean_rel - 1| >= 0.20 (candidate hit); od0_excess: t = 0 OD600 minus median of the plate-run controls (median over runs);",
  "optical_flag: od0_excess > 0.05 and > 5 MAD; post_mean, lo95, hi95, p_inhib20, bayes_call: full-library Bayesian model.",
  "early_excess_max: largest excess of OD600 - OD600(t = 0) over the plate median of library wells during the first 10 h (maximum over plate-runs); early_runs: plate-runs above the threshold (0.090);",
  "decline_max: largest post-peak decline 1 - g(100 h)/max g (wells whose signal exceeded 0.1); decline_runs: plate-runs above the threshold (0.584). Thresholds: 99.5th percentile of the 960 DMSO control wells.",
  "artefact_flag_any: flag_early, flag_decline or optical_flag; position_dependent: candidate hit that is not called without positional correction (plate-median normalization).",
  "*_loo: leave-one-out median polish (each well excluded from its own row and column effects); *_vs_dmso: test against the median of the corrected DMSO controls of each plate-run instead of the plate centre;",
  "*_100: the same analysis with the AUC over 0-100 h."))),
  file.path(SDIR, "S8_Table.xlsx"))

## S9 Table: hits ------------------------------------------------------------------------------------------------------
kin <- read.csv(file.path(TAB, "hits_kinetic_classes.csv"))
hits <- full %>% filter(call, unit_type == "compound") %>% arrange(mean_rel) %>% mutate(no = row_number()) %>%
  left_join(kin %>% select(unit, auc100_rel, od100_rel, mu_rel, delta_t_thr_h, kinetic_class), by = "unit") %>%
  relocate(no)
write_xlsx(list(S9_Table = r3(hits)), file.path(SDIR, "S9_Table.xlsx"))
write.csv(r3(hits), file.path(TAB, "main_table_hits.csv"), row.names = FALSE)

## S10 Table: reference sets -----------------------------------------------------------------------------------------------
write_xlsx(list(Reference_sets = read.csv(file.path(TAB, "known_actives_reference_sets.csv")),
                Recall = read.csv(file.path(TAB, "known_actives_recall.csv")),
                Not_called = read.csv(file.path(TAB, "known_actives_missed.csv"))),
           file.path(SDIR, "S10_Table.xlsx"))

## S11 Table: sensitivity analyses ---------------------------------------------------------------------------------------------
sens <- readRDS(file.path(OUT, "data/sensitivity_results.rds"))
st <- read.csv(file.path(TAB, "sensitivity_analyses.csv"))
cmp18 <- data.frame(compound = core18, revised_call = sapply(core18, function(c) any(prim$call[prim$compound == c])),
                    revised_mean_rel = sapply(core18, function(c) min(prim$mean_rel[prim$compound == c])))
write_xlsx(list(Sensitivity = st, First_analysis_18_hits = r3(cmp18),
                Legacy_reimplementation = r3(leg)), file.path(SDIR, "S11_Table.xlsx"))

## S12 Table: Bayesian model --------------------------------------------------------------------------------------------------
if (file.exists(file.path(TAB, "bayes_full_convergence.csv")))
  write_xlsx(list(Convergence = read.csv(file.path(TAB, "bayes_full_convergence.csv"))), file.path(SDIR, "S12_Table.xlsx"))

## ---- tables added in the second revision (internal number = article number) ----------------------------------------------
rd <- function(f) read.csv(file.path(TAB, f))
## S13 Table: robustness of the null, the threshold and the correction
write_xlsx(list(
  A_leave_one_out_null = rd("r2_A_leave_one_out_null.csv"),
  B_threshold_crossval = rd("r2_B_threshold_crossvalidation.csv"),
  B_threshold_grid = rd("r2_B_threshold_grid.csv"),
  C_reference_level = rd("r2_C_reference_level.csv"),
  D_floor_at_zero = rd("r2_D_floor.csv"),
  E_kinetic_cutoffs = rd("r2_E_kinetic_cutoffs.csv"),
  E_kinetic_stability = rd("r2_E_kinetic_class_stability.csv"),
  G_windows_60_100 = rd("r2_G_windows.csv"),
  H_correction_actives = rd("r2_H_wellcorrection_actives.csv"),
  H_stress_test = rd("r2_H_stress_test.csv"),
  H_actives_per_well = rd("r2_H_actives_per_position.csv"),
  Notes = note(c(
    "A: mock_p05_pct / mock_p01_pct, % of the 304 DMSO mock compounds with P < 0.05 / 0.01; mock_own_fdr05, mock compounds with BH-FDR < 0.05 among mock compounds;",
    "mock_embedded_calls, mock compounds called when tested together with the library (BH over 1,824 units, effect >= 20%); mock_absdev_p99, 99th percentile of |mean AUC_rel - 1| of the mock compounds.",
    "Leave-one-out: for every well, row, column and overall effects of the median polish are re-estimated without that well before its residual is computed.",
    "B: the effect threshold re-estimated on part of the mock compounds (99th percentile of |mean - 1|, or 4 x SD of the mock means) and applied to the held-out mock compounds and to the library;",
    "leave-one-layout-out: 19 folds (16 mock compounds per fold); random half-splits: 1,000 splits of the 304 mock compounds; thr_min/thr_max: range (LOLO) or 2.5th-97.5th percentiles (half-splits).",
    "B grid: library calls, mock calls and mock compounds with |mean - 1| >= threshold for thresholds 0.10-0.30 (FDR < 0.05 throughout).",
    "C: tests against the median AUC_rel of the corrected DMSO controls of each plate-run instead of the plate centre (AUC_rel = 1).",
    "D: wells whose AUC_rel was floored at 0 and the effect of the floor on the moderated-variance prior and on the calls.",
    "E: kinetic classes of the 26 hits for alternative cut-offs of the arrest (default 0.20) and recovery (default 0.80) criteria.",
    "G: AUC over 0-60 h and over 0-100 h, same normalization and test, units called in either window.",
    "H: candidate actives (mean AUC_rel < 0.8 or FDR < 0.2) excluded from the estimation of the well-position correction; stress test: a strong inhibitor (AUC_rel = 0.1) planted",
    "at the same well in k of the other 18 layouts, shift of the mean AUC_rel of 300 inactive units; actives per well: candidate hits and units below 0.8 sharing a well position across layouts."))),
  file.path(SDIR, "S13_Table.xlsx"))
## S14 Table: duplicated compounds and same-drug pairs
write_xlsx(list(Duplicated_compounds = rd("r2_F_duplicate_pairs.csv"), Same_drug_pairs = rd("r2_F_same_drug_pairs.csv"),
                Notes = note(c("Duplicated_compounds: the eight compounds present on two layouts; rel_by_run: AUC_rel in each plate-run; same_well: both copies at the same well position.",
                               "Same_drug_pairs: enantiomers, salts and synonyms identified from the compound names (one row per library unit)."))),
           file.path(SDIR, "S14_Table.xlsx"))
## S15 Table: external potency data (ChEMBL)
ext_dir <- file.path(OUT, "data/external")
info <- if (file.exists(file.path(ext_dir, "chembl_retrieval_info.json"))) jsonlite::fromJSON(file.path(ext_dir, "chembl_retrieval_info.json")) else list()
write_xlsx(list(Compounds = rd("r2_external_chembl_compounds.csv"), Summary = rd("r2_external_chembl_summary.csv"),
                Antifungal_potency = rd("r2_external_antifungal_potency.csv"), Reference_set_AUROC = rd("r2_external_reference_auroc.csv"),
                Records = read.csv(file.path(ext_dir, "prestwick_chembl_records.csv")),
                Notes = note(c(paste0("Source: ChEMBL ", if (!is.null(info$chembl_release)) info$chembl_release else "", ", organism target CHEMBL361 (Saccharomyces cerevisiae), activity types MIC, MIC50, MIC80, IC50, IC80 and GI50;",
                                      " retrieved ", if (!is.null(info$retrieved)) info$retrieved else "", ". ChEMBL data are licensed CC BY-SA 3.0."),
                               "Records on deletion, overexpression, efflux-deficient, hypersensitive or otherwise engineered strains were excluded (regular expression in 17b_match_chembl.py).",
                               "Compounds were matched to the library by normalized name (salts, hydrates and stereodescriptors removed) and by ChEMBL parent; potencies were converted to uM with the parent molecular weight.",
                               "class: active_le10, median potency <= 10 uM (the concentration of the screen); inactive_gt10, > 10 uM.",
                               "Antifungal_potency: the 30 antifungal agents of the reference set R1 with their published potencies and the screened concentration in ug/mL.",
                               "Reference_set_AUROC: AUROC of the screen statistic for the reference set with and without the known inhibitors that are not in the reference set."))),
           file.path(SDIR, "S15_Table.xlsx"))
## S16 Table: optical and curve-shape artefact flags
write_xlsx(list(Summary = rd("r2_I_artefact_flags_summary.csv"),
                Flagged_units = rd("r2_I_artefact_flags_units.csv") %>% filter(any_flag | call) %>% arrange(desc(call), mean_rel),
                Zaltoprofen_row_A = rd("r2_I_zaltoprofen_row.csv"),
                Notes = note(c("early_excess: max over t <= 10 h of [OD600 - OD600(t = 0)] minus the plate median of library wells at the same time (turbidity or colour before growth, e.g. precipitation);",
                               "post_peak_decline: 1 - g(100 h) / max g for wells whose signal exceeded 0.1 (loss of signal after its maximum: fading, lysis, settling or flocculation).",
                               "Thresholds: 99.5th percentile over the 960 DMSO control wells; a unit is flagged when at least one plate-run exceeds a threshold. Mock compounds give the false-flag rate.",
                               "Flagged_units: every library unit or mock compound with a flag, and all candidate hits (all 1,824 units are in S1 Table).",
                               "Zaltoprofen_row_A: baseline-subtracted signal of zaltoprofen, the median of the other library wells of row A and the plate median at 60 and 100 h."))),
           file.path(SDIR, "S16_Table.xlsx"))

## corrections and data audit of the first revision (appendix of the R1 response letter and deposit; not a supporting table)
audit <- data.frame(
  item = c("Duplicate file", "Annotation error, layout 10", "Integration window", "Replicate selection (2024)",
           "Library accounting", "Unique compound count", "Table 4 (submitted) values", "Negative AUC_rel values",
           "Sampling interval in submitted Fig 6", "Variance decomposition (submitted Table 1)", "Z'-factor values",
           "gcplyr reference", "Former Fig 4"),
  finding = c("'placa 1 rep 5' contains exactly the readings of 'placa 1 rep 1' rotated by 180 degrees (well j = well 97 - j).",
              "The compound list assigned Ebselen to well 25 (C1, a control column) and labelled well 23 (B11) as control, although the Prestwick position code of Ebselen is B11. Neither well shows inhibition (AUC within the control range in all runs).",
              "Readings were truncated with t <= 60 h; in 42 of 57 runs the 60-h reading had a timestamp of 60.01-60.02 h and was dropped, so the window was 0-59 h in those runs and 0-60 h in the others.",
              "Layouts 1, 5 and 18 had 4 recorded runs; three per layout were retained in 2024 on the basis of inter-replicate correlation of raw values, which is dominated by positional gradients (see the supporting figure on agreement between plate-runs).",
              "19 layouts x 80 compound wells = 1,520 library wells; layouts 1 and 18 hold 160 compounds; the 17 retained layouts hold 1,360 wells.",
              "1,520 wells correspond to 1,512 distinct compound names (eight compounds are present on two layouts). The submitted count (1,352) pooled duplicated names and excluded layouts 1 and 18; '1,513' and '161' were arithmetic errors.",
              "The rounded values in the submitted Table 4 did not come from the final analysis (e.g. ciclopirox 0.50 vs 0.04 in the submitted Table S1).",
              "Produced by subtracting additive row/column effects from near-zero AUC; in the revision AUC_rel is floored at 0 (no growth).",
              "The submitted Fig 6 stated 'every 30 min'; the plate reader recorded one reading per hour (101 readings over 100 h).",
              "The replicate factor (A/B/C/D) was crossed with layout, although replicate letters do not identify the same day across layouts.",
              "0.206 (submitted Table S3) was computed on all plate-runs pooled; -0.09 (submitted Table 1 and Table S2) was the per-run median; both used pipeline hits as positive controls.",
              "Reference 9 cited a non-existent JOSS DOI; the correct reference is Blazanin 2024, BMC Bioinformatics 25:232.",
              "Its caption described the single-centroid normalization whereas the text described B-scored data, and the range quoted in the text did not match the plotted plates."),
  action = c("Discarded; 60 distinct plate-runs analysed.", "Corrected to the position code (Ebselen = well 23; well 25 = control).",
             "All runs now integrated over the 61 readings with t <= 60.5 h.", "All recorded runs analysed; the submitted selection is a sensitivity analysis.",
             "Corrected in the text.", "Corrected; each layout position is a separate test unit.", "Table regenerated directly from the analysis output.",
             "Floored at 0.", "Corrected.", "Re-fitted with plate-runs nested in layouts.", "Pipeline-derived Z' removed; control-based QC reported.",
             "Corrected.", "Replaced by figures produced by the scripts that compute the values quoted in the text."))
## not a supporting table: it is reported in the appendix of the response letter and in the deposit
write.csv(audit, file.path(TAB, "corrections_log.csv"), row.names = FALSE)

cat("tables written to", SDIR, "\n"); print(list.files(SDIR))
