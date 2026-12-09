## =============================================================================
## 04_qc_variance_benchmark.R  -  PLOS ONE revision
##  (a) per-run QC table (control statistics, compound/control ratio, flags)
##  (b) layout-level pooled CV vs per-run CV (reconciles old S1 Fig vs S2 Table)
##  (c) variance decomposition with the correct nesting: layout / plate-run / residual
##      - control wells, raw AUC (the design question asked by Reviewer 1)
##      - compound wells, after each normalization ("plate variance after normalization")
##  (d) residual positional structure after each normalization
##  (e) inter-replicate ICC(A,1) with bootstrap CIs, one implementation for all methods
##  (f) mock-compound null calibration of each normalization under the revised inference
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col),
                       sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound"))
inv <- read.csv(file.path(TAB, "run_inventory.csv"))
prim_w <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))

## ---- (a) per-run QC ---------------------------------------------------------------
qc <- ws %>% group_by(run_id, layout, rep_num) %>%
  summarise(ctrl_mean = mean(auc60[is_control]), ctrl_median = median(auc60[is_control]),
            ctrl_sd = sd(auc60[is_control]),
            ctrl_cv_pct = 100 * sd(auc60[is_control]) / mean(auc60[is_control]),
            ctrl_rcv_pct = 100 * mad(auc60[is_control]) / median(auc60[is_control]),
            cmpd_median = median(auc60[!is_control]),
            cmpd_to_ctrl = median(auc60[!is_control]) / median(auc60[is_control]),
            col1_to_col12 = median(auc60[col == 1]) / median(auc60[col == 12]),
            .groups = "drop") %>%
  left_join(prim_w %>% filter(is_control) %>% group_by(run_id) %>%
              summarise(ctrl_sd_corrected = sd(y)), by = "run_id") %>%
  left_join(inv %>% select(run_id, used_original), by = "run_id") %>%
  mutate(flag_ctrl_cv20 = ctrl_cv_pct > 20, flag_corrected_sd015 = ctrl_sd_corrected > 0.15)
write.csv(qc %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "S_run_QC.csv"), row.names = FALSE)
cat(sprintf("per-run control CV: median %.1f%% (IQR %.1f-%.1f); runs CV>20%%: %d of %d\n",
            median(qc$ctrl_cv_pct), quantile(qc$ctrl_cv_pct, .25), quantile(qc$ctrl_cv_pct, .75),
            sum(qc$flag_ctrl_cv20), nrow(qc)))
cat("runs with CV>20%:", paste(qc$run_id[qc$flag_ctrl_cv20], round(qc$ctrl_cv_pct[qc$flag_ctrl_cv20], 1), collapse = "; "), "\n")
q51 <- qc %>% filter(run_id %in% inv$run_id[inv$used_original & !inv$layout %in% c(1, 18)])
cat(sprintf("submitted 51 runs: median CV %.1f%% (IQR %.1f-%.1f)\n", median(q51$ctrl_cv_pct),
            quantile(q51$ctrl_cv_pct, .25), quantile(q51$ctrl_cv_pct, .75)))
print(qc %>% filter(layout %in% c(1, 5, 9, 18)) %>% select(run_id, ctrl_mean, ctrl_cv_pct, cmpd_to_ctrl, used_original) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))), n = 30)

## ---- (b) layout-level pooled CV (what the submitted S1 Fig showed) -------------------
lay <- ws %>% filter(is_control) %>% group_by(layout) %>%
  summarise(pooled_cv_submitted_runs = 100 * sd(auc60[run_id %in% inv$run_id[inv$used_original]]) /
              mean(auc60[run_id %in% inv$run_id[inv$used_original]]),
            pooled_cv_all_runs = 100 * sd(auc60) / mean(auc60),
            .groups = "drop") %>%
  left_join(qc %>% group_by(layout) %>% summarise(median_run_cv = median(ctrl_cv_pct),
                                                  max_run_cv = max(ctrl_cv_pct),
                                                  between_run_cv_of_means = 100 * sd(ctrl_mean) / mean(ctrl_mean)),
            by = "layout")
write.csv(lay %>% mutate(across(where(is.numeric), ~ round(.x, 1))), file.path(TAB, "S_layout_CV.csv"), row.names = FALSE)
print(as.data.frame(lay %>% mutate(across(where(is.numeric), ~ round(.x, 1)))))

## ---- (c) variance decomposition -----------------------------------------------------------
vc_tab <- function(fit, label) {
  v <- as.data.frame(VarCorr(fit)); v$pct <- 100 * v$vcov / sum(v$vcov)
  data.frame(model = label, component = v$grp, variance = v$vcov, sd = v$sdcor, pct = v$pct)
}
cc <- ws %>% filter(is_control) %>% mutate(layout_f = factor(layout), run_f = factor(run_id))
vc1 <- vc_tab(lmer(auc60 ~ 1 + (1 | layout_f) + (1 | run_f), data = cc), "Control wells, raw AUC, all 60 runs")
cc51 <- cc %>% filter(run_id %in% inv$run_id[inv$used_original & !inv$layout %in% c(1, 18)])
vc2 <- vc_tab(lmer(auc60 ~ 1 + (1 | layout_f) + (1 | run_f), data = cc51), "Control wells, raw AUC, submitted 51 runs")
## the submitted Table 1 model: all wells of the 51 runs, auc ~ (1|Plate) + (1|Replicate letter)
w51 <- ws %>% filter(run_id %in% inv$run_id[inv$used_original & !inv$layout %in% c(1, 18)]) %>%
  mutate(layout_f = factor(layout), run_f = factor(run_id), repl = factor(rep_num))
vc3 <- vc_tab(lmer(auc60 ~ 1 + (1 | layout_f) + (1 | repl), data = w51),
              "All wells, raw AUC, submitted model (replicate crossed, 51 runs)")
vc4 <- vc_tab(lmer(auc60 ~ 1 + (1 | layout_f) + (1 | run_f), data = w51),
              "All wells, raw AUC, plate-run nested in layout (51 runs)")
vc_all <- bind_rows(vc1, vc2, vc3, vc4)
## after normalization: compound wells, layout / run / compound unit / residual
methods <- c(raw = "raw", ctrl_median = "ctrl_median", plate_median = "plate_median",
             medoid = "medoid", bscore10_ctrl = "bscore10_ctrl", bscore_classic = "bscore_classic",
             rz_plate = "rz_plate", rz_ctrl = "rz_ctrl", bscore12_plate = "bscore12_plate",
             bscore12_wc = "bscore12_wc")
norm_all <- lapply(methods, function(m) normalize_runs(ws, m))
vc_norm <- bind_rows(lapply(names(norm_all), function(m) {
  d <- norm_all[[m]] %>% filter(!is_control, !is.na(y)) %>%
    mutate(layout_f = factor(layout), run_f = factor(run_id), unit_f = factor(unit))
  ## restrict to the inactive bulk so that true hits do not dominate the unit variance
  q <- quantile(d$y, c(0.02, 0.98)); d <- d %>% group_by(unit) %>% filter(all(y > q[1] & y < q[2])) %>% ungroup()
  f <- suppressMessages(lmer(y ~ 1 + (1 | layout_f) + (1 | run_f) + (1 | unit_f), data = d))
  vc_tab(f, m)
}))
write.csv(vc_all %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "S_variance_components_raw.csv"), row.names = FALSE)
write.csv(vc_norm %>% mutate(across(where(is.numeric), ~ round(.x, 5))), file.path(TAB, "S_variance_components_normalized.csv"), row.names = FALSE)
print(vc_all %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
print(vc_norm %>% select(model, component, pct) %>% mutate(pct = round(pct, 1)) %>%
        pivot_wider(names_from = component, values_from = pct))

## ---- (d) residual positional structure: R^2 of additive row+col model per run -----------
pos_r2 <- bind_rows(lapply(names(norm_all), function(m) {
  d <- norm_all[[m]] %>% filter(!is.na(y))
  d %>% group_by(run_id) %>% group_modify(function(x, k) {
    xc <- x %>% filter(!is_control)
    f <- lm(y ~ factor(row) + factor(col), data = xc)
    ## edge (rows A/H, cols 2/11) minus interior median, compound wells
    e <- xc$row %in% c("A", "H") | xc$col %in% c(2, 11)
    data.frame(r2_rowcol = summary(f)$r.squared,
               edge_minus_interior = (median(xc$y[e]) - median(xc$y[!e])) / mad(xc$y),
               ctrl_minus_cmpd = (median(x$y[x$is_control]) - median(xc$y)) / mad(xc$y))
  }) %>% ungroup() %>% summarise(method = m, r2_rowcol_median = median(r2_rowcol),
                                 abs_edge_interior_median = median(abs(edge_minus_interior)),
                                 abs_ctrl_cmpd_median = median(abs(ctrl_minus_cmpd)))
}))

## ---- (e) ICC(A,1) with bootstrap CIs (compound units of layouts with exactly 3 runs) ---------
icc_tab <- bind_rows(lapply(names(norm_all), function(m) {
  d <- norm_all[[m]] %>% filter(!is_control) %>% group_by(layout) %>% filter(n_distinct(run_id) == 3) %>%
    mutate(slot = dense_rank(rep_num)) %>% ungroup()
  M <- d %>% select(unit, slot, y) %>% pivot_wider(names_from = slot, values_from = y)
  b <- icc_boot(as.matrix(M[, -1]), B = 500)
  data.frame(method = m, icc = b["icc"], icc_lo = b["lo"], icc_hi = b["hi"])
}))

## ---- (f) mock-null calibration under the revised inference ------------------------------
null_value <- c(raw = NA, ctrl_median = 1, plate_median = 1, medoid = 1, bscore10_ctrl = 1,
                bscore_classic = 0, rz_plate = 0, rz_ctrl = 0, bscore12_plate = 1, bscore12_wc = 1)
cal <- bind_rows(lapply(names(norm_all), function(m) {
  if (is.na(null_value[m])) return(data.frame(method = m, mock_p05_pct = NA, mock_p01_pct = NA))
  d <- norm_all[[m]] %>% group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  mk <- d %>% filter(unit_type == "mock")
  if (all(is.na(mk$y))) return(data.frame(method = m, mock_p05_pct = NA, mock_p01_pct = NA))
  r <- limma_units(mk %>% select(unit, rep_slot, y), null_value = null_value[m])
  data.frame(method = m, mock_p05_pct = 100 * mean(r$p < 0.05), mock_p01_pct = 100 * mean(r$p < 0.01))
}))
bench <- pos_r2 %>% left_join(icc_tab, by = "method") %>% left_join(cal, by = "method")
write.csv(bench %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "normalization_benchmark_partA.csv"), row.names = FALSE)
print(bench %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
saveRDS(norm_all, file.path(OUT, "data/normalizations_all.rds"))
