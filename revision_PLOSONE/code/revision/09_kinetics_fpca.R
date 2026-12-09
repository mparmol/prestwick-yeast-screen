## =============================================================================
## 09_kinetics_fpca.R  -  PLOS ONE revision
##  (1) per-well statistics (empirical AUC 0-60 h and 0-100 h, logistic fit k, r and
##      area under the fitted logistic curve, mu_max, tangent lag, time to dOD = 0.1)
##  (2) real-data comparison of summary statistics against the external reference sets
##      (R1 antifungals + R2 antiseptics) and the mock-compound null
##  (3) kinetic decomposition of the hits over the full 100-h recording: growth arrest,
##      reduced yield, or delayed growth with recovery (lag extension)
##  (4) fPCA on amplitude-standardized curves (shape only), as requested by the editor
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
suppressMessages(library(refund))
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5")
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col),
                       sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound")) %>% arrange(run_id, well_idx)
f_base <- file.path(OUT, "data/well_stats_all.rds")
if (!file.exists(f_base)) {
  curves <- dat %>% arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>%
    summarise(t = list(time_h), od = list(od), .groups = "drop")
  st <- lapply(seq_len(nrow(curves)), function(i) well_stats(curves$t[[i]], curves$od[[i]]))
  base <- bind_cols(curves[, c("run_id", "well_idx")], as.data.frame(do.call(rbind, st)))
  saveRDS(base, f_base)
}
base <- readRDS(f_base)
ws <- ws %>% select(-any_of(c("auc60", "auc100", "od60", "od100"))) %>% left_join(base, by = c("run_id", "well_idx"))
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
refs <- readRDS(file.path(OUT, "data/reference_sets.rds"))
cat(sprintf("logistic fits: %d wells, failures %d; median pseudo-R2 %.3f; >=0.90 in %.1f%%\n",
            nrow(ws), sum(is.na(ws$k)), median(ws$rsq_like, na.rm = TRUE), 100 * mean(ws$rsq_like >= 0.9, na.rm = TRUE)))

## ---- (2) statistics vs external reference and mock null -------------------------------------
STATS <- c(auc60 = "Empirical AUC 0-60 h", auc100 = "Empirical AUC 0-100 h",
           auc_l = "Area under fitted logistic (0-60 h)", k = "Logistic carrying capacity k",
           r = "Logistic rate r", mu_max = "Maximum growth rate", lag = "Tangent lag time",
           t_thr = "Time to dOD600 = 0.1", od60 = "dOD600 at 60 h")
stat_eval <- bind_rows(lapply(names(STATS), function(s) {
  ws$v <- ws[[s]]
  nb <- normalize_runs(ws, "bscore12_wc", val = "v") %>% group_by(layout) %>%
    mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  rc <- limma_units(nb %>% filter(unit_type == "compound") %>% select(unit, rep_slot, y))
  rm <- limma_units(nb %>% filter(unit_type == "mock") %>% select(unit, rep_slot, y))
  rc <- rc %>% left_join(prim %>% select(unit, compound), by = "unit")
  lab <- rc$compound %in% c(refs$R1, refs$R2)
  data.frame(statistic = STATS[s], key = s,
             auroc_ref = as.numeric(pROC::auc(pROC::roc(lab, -log10(rc$p), quiet = TRUE, direction = "<"))),
             n_fdr05 = sum(rc$fdr < 0.05), ref_called = sum(rc$fdr < 0.05 & lab),
             mock_p05_pct = 100 * mean(rm$p < 0.05),
             icc_note = NA)
}))
print(stat_eval %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
write.csv(stat_eval %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "statistics_vs_reference.csv"), row.names = FALSE)

## ---- (3) kinetic decomposition of the hits ------------------------------------------------------
rel <- ws %>% group_by(run_id) %>%
  mutate(auc60_rel = auc60 / median(auc60[!is_control]), auc100_rel = auc100 / median(auc100[!is_control]),
         od60_rel = od60 / median(od60[!is_control]), od100_rel = od100 / median(od100[!is_control]),
         odmax_rel = pmax(od60, od100) / median(pmax(od60, od100)[!is_control]),
         mu_rel = mu_max / median(mu_max[!is_control]),
         dthr = t_thr - median(t_thr[!is_control])) %>% ungroup()
hits <- prim %>% filter(call)
kin <- rel %>% filter(unit %in% hits$unit) %>% group_by(unit) %>%
  summarise(auc60_rel = mean(auc60_rel), auc100_rel = mean(auc100_rel), od60_rel = mean(od60_rel),
            od100_rel = mean(od100_rel), mu_rel = mean(mu_rel), delta_t_thr_h = mean(dthr),
            reached_thr_all = all(t_thr < 100), .groups = "drop") %>%
  left_join(hits %>% select(unit, compound, mean_rel, fdr), by = "unit") %>%
  mutate(kinetic_class = case_when(
    od100_rel < 0.2 ~ "growth arrest (no growth by 100 h)",
    od100_rel >= 0.8 ~ "delayed or slower growth, full yield recovered by 100 h",
    TRUE ~ "persistent partial inhibition (reduced yield at 100 h)")) %>% arrange(mean_rel)
print(kin %>% select(compound, mean_rel, auc100_rel, od100_rel, mu_rel, delta_t_thr_h, kinetic_class) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))), n = 40)
write.csv(kin %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "hits_kinetic_classes.csv"), row.names = FALSE)
cat("kinetic classes:\n"); print(table(kin$kinetic_class))

## ---- (4) fPCA: amplitude-included (as submitted) and amplitude-standardized (shape only) ------------
grid <- seq(0, 60, by = 0.5)
cm <- dat %>% filter(time_h <= 60.5) %>% arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>%
  summarise(g = list(approx(time_h, pmax(od - od[1], 0), xout = grid, rule = 2)$y), .groups = "drop") %>%
  left_join(ws %>% select(run_id, well_idx, unit, unit_type, is_control), by = c("run_id", "well_idx"))
G <- do.call(rbind, cm$g)
## amplitude-included: each curve divided by the plate-run median compound curve level
lvl <- tapply(rowMeans(G)[!cm$is_control], cm$run_id[!cm$is_control], median)
Ga <- G / as.numeric(lvl[match(cm$run_id, names(lvl))])
## centre per plate-run, as in the submitted analysis
for (r in unique(cm$run_id)) { i <- cm$run_id == r; Ga[i, ] <- sweep(Ga[i, ], 2, colMeans(Ga[i, ])) }
## shape only: each curve divided by its own mean level (curves with negligible growth removed)
keep <- rowMeans(G) > 0.05
Gs <- G[keep, ] / rowMeans(G[keep, ])
fp_a <- fpca.face(Ga, argvals = grid, pve = 0.99)
fp_s <- fpca.face(Gs, argvals = grid, pve = 0.99)
pve_a <- fp_a$evalues / sum(fp_a$evalues); pve_s <- fp_s$evalues / sum(fp_s$evalues)
cat(sprintf("fPCA amplitude-included: fPC1 %.1f%%, fPC2 %.1f%%\n", 100 * pve_a[1], 100 * pve_a[2]))
cat(sprintf("fPCA shape-only (n=%d curves): fPC1 %.1f%%, fPC2 %.1f%%, fPC3 %.1f%%\n", sum(keep),
            100 * pve_s[1], 100 * pve_s[2], 100 * pve_s[3]))
## unit-level shape scores; mock-compound null envelope (99.5% of |mean score|)
sc <- data.frame(unit = cm$unit[keep], unit_type = cm$unit_type[keep], s1 = fp_s$scores[, 1], s2 = fp_s$scores[, 2]) %>%
  group_by(unit, unit_type) %>% summarise(s1 = mean(s1), s2 = mean(s2), n = n(), .groups = "drop")
env1 <- quantile(abs(sc$s1[sc$unit_type == "mock"]), 0.995); env2 <- quantile(abs(sc$s2[sc$unit_type == "mock"]), 0.995)
shape_out <- sc %>% filter(unit_type == "compound", abs(s1) > env1 | abs(s2) > env2) %>%
  left_join(prim %>% select(unit, compound, mean_rel, fdr, call), by = "unit") %>% arrange(desc(abs(s1)))
cat(sprintf("compound units outside the mock 99.5%% shape envelope: %d (of which AUC hits: %d)\n",
            nrow(shape_out), sum(shape_out$call, na.rm = TRUE)))
print(shape_out %>% select(compound, s1, s2, mean_rel, fdr, call) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40)
## correlation of amplitude-included fPC1 with AUC_rel (unit means), all and outside the null bulk
ua <- data.frame(unit = cm$unit, f1 = fp_a$scores[, 1]) %>% group_by(unit) %>% summarise(f1 = mean(f1)) %>%
  left_join(prim %>% select(unit, unit_type, mean_rel, call), by = "unit") %>% filter(unit_type == "compound")
cat(sprintf("fPC1 (amplitude) vs AUC_rel: Pearson %.3f ; Spearman %.3f ; among |AUC_rel-1|>0.2: Pearson %.3f (n=%d)\n",
            cor(ua$f1, ua$mean_rel), cor(ua$f1, ua$mean_rel, method = "spearman"),
            cor(ua$f1[abs(ua$mean_rel - 1) > 0.2], ua$mean_rel[abs(ua$mean_rel - 1) > 0.2]),
            sum(abs(ua$mean_rel - 1) > 0.2)))
saveRDS(list(grid = grid, fp_a = fp_a, fp_s = fp_s, pve_a = pve_a, pve_s = pve_s, sc = sc, env = c(env1, env2),
             shape_out = shape_out, ua = ua), file.path(OUT, "data/fpca_revised.rds"))
write.csv(shape_out %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "fpca_shape_outliers.csv"), row.names = FALSE)
write.csv(data.frame(component = 1:5, pve_amplitude_included = round(100 * pve_a[1:5], 2),
                     pve_shape_only = round(100 * pve_s[1:5], 2)), file.path(TAB, "fpca_variance_explained.csv"), row.names = FALSE)
