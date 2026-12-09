## =============================================================================
## 13_key_numbers.R  -  every number quoted in the revised manuscript and the
## response letter, printed from the analysis outputs (no manual transcription)
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
sink(file.path(OUT, "output/key_numbers.txt"), split = TRUE)
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5")
qc <- read.csv(file.path(TAB, "S_run_QC.csv"))
cat("== design ==\n"); print(table(table(unique(ws[, c("layout", "run_id")])$layout)))
cat(sprintf("t0 OD600 of control wells: median %.3f (IQR %.3f-%.3f); compound wells median %.3f\n",
            median(ws$od0[ws$is_control]), quantile(ws$od0[ws$is_control], .25), quantile(ws$od0[ws$is_control], .75),
            median(ws$od0[!ws$is_control])))
cat(sprintf("control AUC per run: median of run medians %.1f (range %.1f-%.1f)\n", median(qc$ctrl_median), min(qc$ctrl_median), max(qc$ctrl_median)))
cat(sprintf("per-run control CV (60 runs): median %.1f%% IQR %.1f-%.1f; >20%%: %d (%s)\n", median(qc$ctrl_cv_pct),
            quantile(qc$ctrl_cv_pct, .25), quantile(qc$ctrl_cv_pct, .75), sum(qc$ctrl_cv_pct > 20),
            paste(qc$run_id[qc$ctrl_cv_pct > 20], collapse = ",")))
cat(sprintf("compound/control median ratio per run: range %.2f-%.2f; runs < 0.8: %d\n", min(qc$cmpd_to_ctrl), max(qc$cmpd_to_ctrl), sum(qc$cmpd_to_ctrl < 0.8)))
cat(sprintf("col1/col12 control ratio: median %.2f (range %.2f-%.2f)\n", median(qc$col1_to_col12), min(qc$col1_to_col12), max(qc$col1_to_col12)))
rel <- ws %>% group_by(run_id) %>% mutate(v = auc60 / median(auc60[!is_control])) %>% ungroup()
cat("median relative AUC by column:\n"); print(round(tapply(rel$v, rel$col, median), 3))
cat("median relative AUC by row (compound wells):\n"); print(round(tapply(rel$v[!rel$is_control], rel$row[!rel$is_control], median), 3))
cat("\n== layout CV ==\n"); print(read.csv(file.path(TAB, "S_layout_CV.csv")) %>% filter(layout %in% c(1, 2, 9, 18)))
cat("\n== variance components ==\n"); print(read.csv(file.path(TAB, "S_variance_components_raw.csv")))
vn <- read.csv(file.path(TAB, "S_variance_components_normalized.csv"))
print(vn %>% select(model, component, pct) %>% pivot_wider(names_from = component, values_from = pct))
cat("\n== normalization benchmark ==\n"); print(read.csv(file.path(TAB, "normalization_benchmark_partA.csv")))
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
cmp <- prim %>% filter(unit_type == "compound"); mck <- prim %>% filter(unit_type == "mock")
cat("\n== primary ==\n")
cat(sprintf("compound units %d, names %d, mock units %d\n", nrow(cmp), n_distinct(cmp$compound), nrow(mck)))
cat(sprintf("prior df %.2f ; median posterior residual SD %.3f\n", median(cmp$df_total - cmp$n_rep + 1), sqrt(median(cmp$s2_post))))
cat(sprintf("FDR<0.05 %d ; calls %d (inhib %d, enh %d); FDR<0.05 but |eff|<0.2: %s\n", sum(cmp$fdr < 0.05), sum(cmp$call),
            sum(cmp$call_dir == "inhibitor"), sum(cmp$call_dir == "enhancer"),
            paste(cmp$compound[cmp$fdr < 0.05 & !cmp$call], round(cmp$mean_rel[cmp$fdr < 0.05 & !cmp$call], 3), collapse = "; ")))
cat(sprintf("largest p among FDR<0.05: %.2e\n", max(cmp$p[cmp$fdr < 0.05])))
cat(sprintf("compound p<0.05 %.1f%% p<0.01 %.1f%%\n", 100 * mean(cmp$p < 0.05), 100 * mean(cmp$p < 0.01)))
cat(sprintf("mock: p<0.05 %.1f%% (%d), p<0.01 %.1f%%, own FDR<0.05 %d, embedded FDR<0.05 %d, embedded calls %d, |eff|>=0.2 %d, 99th pct |eff| %.3f, max %.3f, SD of means %.3f\n",
            100 * mean(mck$p < 0.05), sum(mck$p < 0.05), 100 * mean(mck$p < 0.01), sum(mck$fdr < 0.05), sum(mck$fdr_embedded < 0.05),
            sum(mck$call_embedded), sum(abs(mck$mean_rel - 1) >= 0.2), quantile(abs(mck$mean_rel - 1), .99), max(abs(mck$mean_rel - 1)), sd(mck$mean_rel)))
ctl <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds")) %>% filter(is_control)
cat(sprintf("SD of single control well AUC_rel %.3f ; SD of mean of 3 -> %.3f ; 0.2 / that = %.1f\n", sd(ctl$y), sd(ctl$y) / sqrt(3), 0.2 / (sd(ctl$y) / sqrt(3))))
h <- cmp %>% filter(call) %>% arrange(mean_rel)
cat("hits:\n"); print(h %>% select(compound, layout, position, n_rep, mean_rel, p, fdr) %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
cat("\n== duplicates ==\n"); print(cmp %>% group_by(compound) %>% filter(n() > 1) %>% ungroup() %>% select(compound, layout, mean_rel, fdr, call) %>% arrange(compound))
cat("\n== optical flags ==\n"); print(read.csv(file.path(TAB, "primary_compound_results.csv")) %>% filter(optical_flag) %>% select(compound, layout, od0_excess, mean_rel, fdr, call))
cat("\n== sensitivity ==\n"); print(read.csv(file.path(TAB, "sensitivity_analyses.csv")))
leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
core18 <- setdiff(leg$unit[leg$call_legacy], c("Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid"))
cat(sprintf("\nsubmitted core 18 called in revised primary: %d\n", sum(sapply(core18, function(c) any(cmp$call[cmp$compound == c])))))
cat("new hits relative to the 18 first-analysis hits:", paste(setdiff(h$compound, core18), collapse = "; "), "\n")
cat("\n== legacy ==\n"); cat(sprintf("units %d anova %d lmm %d both %d\n", nrow(leg), sum(leg$fdr_anova < 0.05), sum(leg$fdr_lmm < 0.05), sum(leg$call_legacy)))
pv <- read.csv(file.path(TAB, "pvalues_all_models.csv")); print(pv %>% group_by(model, set) %>% summarise(n = n(), p05 = round(100 * mean(p < 0.05), 1), p01 = round(100 * mean(p < 0.01), 1), .groups = "drop"))
cat("\n== references ==\n"); print(read.csv(file.path(TAB, "known_actives_recall.csv")))
cat("\n== statistics ==\n"); print(read.csv(file.path(TAB, "statistics_vs_reference.csv")) %>% select(-icc_note))
cat("\n== kinetics ==\n"); k <- read.csv(file.path(TAB, "hits_kinetic_classes.csv")); print(table(k$kinetic_class))
print(k %>% select(compound, mean_rel, auc100_rel, od100_rel, kinetic_class) %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
cat("\n== fpca ==\n"); print(read.csv(file.path(TAB, "fpca_variance_explained.csv"))); print(read.csv(file.path(TAB, "fpca_shape_outliers.csv")))
if (file.exists(file.path(TAB, "bayes_full_convergence.csv"))) { cat("\n== bayes ==\n"); print(t(read.csv(file.path(TAB, "bayes_full_convergence.csv")))) }
if (file.exists(file.path(TAB, "simulation_summary.csv"))) { cat("\n== simulation ==\n"); print(read.csv(file.path(TAB, "simulation_summary.csv"))) }
if (file.exists(file.path(TAB, "spikein_summary.csv"))) { cat("\n== spike-in ==\n"); print(read.csv(file.path(TAB, "spikein_summary.csv")) %>% filter(stat == "auc60" | method == "revised_FDR")) }
if (file.exists(file.path(TAB, "simulation_grid_summary.csv"))) { cat("\n== simulation scenarios (R2) ==\n")
  print(read.csv(file.path(TAB, "simulation_grid_summary.csv")) %>% filter(method %in% c("revised", "revised_noWC", "legacy_both", "bscore_mt", "robust_z_mt", "ctrl_median_mt", "bscore_classic")) %>%
          select(scenario, method, sensitivity, fdr_strict, sens_matched_fdr05, mock_p05)) }
cat("\n== real calls by method ==\n"); print(read.csv(file.path(TAB, "real_calls_by_method.csv")))
for (f in sort(list.files(TAB, pattern = "^r2_.*[.]csv$"))) {          # second-revision analyses (17_R2_robustness.R, 17c)
  d <- read.csv(file.path(TAB, f)); cat("\n==", sub("[.]csv$", "", f), "==\n")
  if (nrow(d) > 60) { cat(nrow(d), "rows; first 20:\n"); print(head(d, 20)) } else print(d)
}
sink()
