## =============================================================================
## 17_R2_robustness.R  -  PLOS ONE revision R2 (PONE-D-26-39244R1)
## Analyses added in response to the academic editor and reviewer 3:
##  (A) leave-one-out positional correction: no well contributes to its own row, column or
##      overall effect (editor 2: the mock-compound null with controls inside the median polish)
##  (B) the 20% threshold set on part of the mock compounds and tested on the rest
##      (leave-one-layout-out and 1,000 random half-splits) (editor 2)
##  (C) reference level: plate centre versus the corrected DMSO controls of the same plate-run
##      (editor 5)
##  (D) flooring of AUC_rel at zero and the variance prior of the moderated test (minor 6)
##  (E) sensitivity of the kinetic classes to the 20% / 80% cut-offs (minor 6)
##  (F) agreement of the eight duplicated compounds and of other same-drug pairs (editor 8)
##  (G) AUC windows 0-60 h and 0-100 h side by side (minor 5)
##  (H) sensitivity of the well-position correction to active compounds at the same position
##      in other layouts (reviewer 3)
##  (I) curve-shape flags for optical or precipitation artefacts (editor 7, reviewer 3)
## Outputs: output/tables/r2_*.csv, data/r2_robustness.rds
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
FDR_T <- 0.05; DELTA <- 0.20
set.seed(2027)
ws_all <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup() %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col), sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound"))
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
nb_prim <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))
sens <- readRDS(file.path(OUT, "data/sensitivity_results.rds"))
cmp <- prim %>% filter(unit_type == "compound"); mck <- prim %>% filter(unit_type == "mock")
hits <- cmp %>% filter(call) %>% arrange(mean_rel)
R2 <- list()

## same procedure as 02_primary_analysis.R, on an already normalized well table --------------
fit_units <- function(nb) {
  nb <- nb %>% group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  info <- nb %>% distinct(unit, unit_type, layout, compound, position)
  f <- function(d) limma_units(d %>% select(unit, rep_slot, y)) %>% left_join(info, by = "unit")
  rc <- f(nb %>% filter(unit_type == "compound")); rm <- f(nb %>% filter(unit_type == "mock")); re <- f(nb)
  rc$fdr_embedded <- re$fdr[match(rc$unit, re$unit)]; rm$fdr_embedded <- re$fdr[match(rm$unit, re$unit)]
  res <- bind_rows(rc, rm)
  res$call <- res$fdr < FDR_T & abs(res$mean_rel - 1) >= DELTA
  res$call_embedded <- res$fdr_embedded < FDR_T & abs(res$mean_rel - 1) >= DELTA
  res
}
summ_fit <- function(res, label) {
  c_ <- res %>% filter(unit_type == "compound"); m_ <- res %>% filter(unit_type == "mock")
  h <- c_$unit[c_$call]
  data.frame(analysis = label, mock_p05_pct = 100 * mean(m_$p < 0.05), mock_p01_pct = 100 * mean(m_$p < 0.01),
             mock_own_fdr05 = sum(m_$fdr < 0.05), mock_embedded_calls = sum(m_$call_embedded),
             mock_absdev_p99 = unname(quantile(abs(m_$mean_rel - 1), 0.99)), mock_sd_means = sd(m_$mean_rel),
             library_p05_pct = 100 * mean(c_$p < 0.05), calls = length(h),
             shared_with_primary = length(intersect(h, hits$unit)), new_calls = paste(c_$compound[c_$call & !c_$unit %in% hits$unit], collapse = "; "),
             lost_calls = paste(hits$compound[!hits$unit %in% h], collapse = "; "))
}

## ---- (A) leave-one-out positional correction ---------------------------------------------
nb_loo <- normalize_runs(ws_all, "bscore12_loo_wc")
loo <- fit_units(nb_loo)
## a stricter null: the mock unit's own wells are also removed from the well-position correction
## (the leave-layout-out correction already excludes them, because a mock unit is a position of one layout)
tabA <- bind_rows(summ_fit(prim, "Primary (well in its own row/column effect)"),
                  summ_fit(loo, "Leave-one-out median polish (well excluded from its own effects)"))
print(tabA)
write.csv(tabA %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_A_leave_one_out_null.csv"), row.names = FALSE)
R2$loo <- loo

## ---- (B) threshold chosen on part of the mock compounds, tested on the rest -------------------
eff_m <- abs(mck$mean_rel - 1); lay_m <- mck$layout
thr_rules <- list(p99 = function(e) unname(quantile(e, 0.99)), sd4 = function(e) 4 * sd(e))
cv_rows <- list(); thr_draws <- list()
for (rn in names(thr_rules)) {
  ## leave-one-layout-out
  heldout_calls <- 0; lib_calls <- c(); thrs <- c()
  for (L in sort(unique(lay_m))) {
    th <- thr_rules[[rn]](eff_m[lay_m != L])  # for sd4: SD of mean deviations (signed) -> use signed values
    if (rn == "sd4") th <- 4 * sd(mck$mean_rel[lay_m != L])
    thrs <- c(thrs, th)
    te <- mck[lay_m == L, ]
    heldout_calls <- heldout_calls + sum(te$fdr_embedded < FDR_T & abs(te$mean_rel - 1) >= th)
    lib_calls <- c(lib_calls, sum(cmp$fdr < FDR_T & abs(cmp$mean_rel - 1) >= th))
  }
  cv_rows[[paste0(rn, "_lolo")]] <- data.frame(rule = rn, scheme = "leave-one-layout-out (19 folds)",
    thr_median = median(thrs), thr_min = min(thrs), thr_max = max(thrs),
    heldout_mock_units = nrow(mck), heldout_mock_calls = heldout_calls, heldout_call_rate_pct = 100 * heldout_calls / nrow(mck),
    library_calls_median = median(lib_calls), library_calls_min = min(lib_calls), library_calls_max = max(lib_calls))
  ## random half-splits
  B <- 1000; hs <- replicate(B, {
    tr <- sample(nrow(mck), nrow(mck) %/% 2)
    th <- if (rn == "p99") unname(quantile(eff_m[tr], 0.99)) else 4 * sd(mck$mean_rel[tr])
    te <- mck[-tr, ]
    c(th = th, held = sum(te$fdr_embedded < FDR_T & abs(te$mean_rel - 1) >= th), n = nrow(te),
      lib = sum(cmp$fdr < FDR_T & abs(cmp$mean_rel - 1) >= th))
  })
  thr_draws[[rn]] <- rbind(data.frame(rule = rn, scheme = "lolo", fold = seq_along(thrs), thr = thrs, held = NA, lib = lib_calls),
                           data.frame(rule = rn, scheme = "half", fold = seq_len(B), thr = hs["th", ], held = hs["held", ], lib = hs["lib", ]))
  cv_rows[[paste0(rn, "_half")]] <- data.frame(rule = rn, scheme = "random half-splits (1,000)",
    thr_median = median(hs["th", ]), thr_min = unname(quantile(hs["th", ], 0.025)), thr_max = unname(quantile(hs["th", ], 0.975)),
    heldout_mock_units = mean(hs["n", ]), heldout_mock_calls = mean(hs["held", ]),
    heldout_call_rate_pct = 100 * mean(hs["held", ] / hs["n", ]),
    library_calls_median = median(hs["lib", ]), library_calls_min = min(hs["lib", ]), library_calls_max = max(hs["lib", ]))
}
tabB <- bind_rows(cv_rows)
## how far the mock compounds are from the 0.20 floor, by the FDR criterion
tabB$note <- c("thr = 99th percentile of |mean AUC_rel - 1| of the training mock compounds", "", "thr = 4 x SD of the mean AUC_rel of the training mock compounds", "")
print(tabB)
write.csv(tabB %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_B_threshold_crossvalidation.csv"), row.names = FALSE)
## number of library calls as a function of the threshold (for the response letter)
thr_grid <- data.frame(threshold = seq(0.10, 0.30, 0.025)) %>% rowwise() %>%
  mutate(library_calls = sum(cmp$fdr < FDR_T & abs(cmp$mean_rel - 1) >= threshold),
         mock_embedded_calls = sum(mck$fdr_embedded < FDR_T & abs(mck$mean_rel - 1) >= threshold),
         mock_absdev_ge = sum(abs(mck$mean_rel - 1) >= threshold)) %>% ungroup()
write.csv(thr_grid, file.path(TAB, "r2_B_threshold_grid.csv"), row.names = FALSE)
print(thr_grid)

## ---- (C) reference level: plate centre vs corrected DMSO controls of the same plate-run ----------
cref <- nb_prim %>% filter(is_control) %>% group_by(run_id) %>% summarise(ctrl_med = median(y), ctrl_mean = mean(y), .groups = "drop")
nb_dmso <- nb_prim %>% left_join(cref, by = "run_id") %>% mutate(y = pmax(y - ctrl_med + 1, 0))
dmso <- fit_units(nb_dmso)
tabC <- bind_rows(summ_fit(prim, "Plate centre (AUC_rel = 1), primary"),
                  summ_fit(dmso, "Corrected DMSO controls of the same plate-run")) %>%
  mutate(ctrl_median_of_run_medians = c(median(cref$ctrl_med), median(cref$ctrl_med)),
         ctrl_run_median_min = min(cref$ctrl_med), ctrl_run_median_max = max(cref$ctrl_med))
print(tabC)
write.csv(tabC %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_C_reference_level.csv"), row.names = FALSE)
R2$dmso <- dmso; R2$cref <- cref

## ---- (D) flooring at zero --------------------------------------------------------------------------
nb_nf <- well_correct(normalize_runs(ws_all, "bscore12_nofloor"), floor0 = FALSE)
nf <- fit_units(nb_nf)
cw <- nb_prim %>% filter(unit_type == "compound")
fl <- cw %>% group_by(unit) %>% summarise(n0 = sum(y == 0), n = n(), .groups = "drop")
prior_of <- function(nb) {
  nb <- nb %>% filter(unit_type == "compound") %>% group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  w <- nb %>% select(unit, rep_slot, y) %>% mutate(y = y - 1) %>% pivot_wider(names_from = rep_slot, values_from = y)
  M <- as.matrix(w[, -1]); f <- eBayes(lmFit(M, matrix(1, ncol(M), 1)), robust = TRUE)
  c(s0 = sqrt(median(f$s2.prior)), df_prior = median(f$df.prior))
}
## prior without the units whose values are all floored (zero variance)
allzero <- fl$unit[fl$n0 == fl$n]
p_fl <- prior_of(nb_prim); p_nf <- prior_of(nb_nf); p_ex <- prior_of(nb_prim %>% filter(!unit %in% allzero))
tabD <- bind_rows(summ_fit(prim, "Floored at 0 (primary)"), summ_fit(nf, "Not floored")) %>%
  mutate(prior_s0 = c(p_fl[["s0"]], p_nf[["s0"]]), prior_df = c(p_fl[["df_prior"]], p_nf[["df_prior"]]),
         prior_s0_without_allzero_units = c(p_ex[["s0"]], NA), prior_df_without_allzero_units = c(p_ex[["df_prior"]], NA),
         floored_wells = c(sum(cw$y == 0), 0), units_with_floored_wells = c(sum(fl$n0 > 0), 0),
         units_all_wells_floored = c(length(allzero), 0))
print(tabD)
write.csv(tabD %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_D_floor.csv"), row.names = FALSE)

## ---- (E) kinetic classes: cut-off sensitivity ---------------------------------------------------------
kin <- read.csv(file.path(TAB, "hits_kinetic_classes.csv"))
cls_of <- function(x, a, b) ifelse(x < a, "arrest", ifelse(x >= b, "delayed, recovered", "partial"))
base_cls <- cls_of(kin$od100_rel, 0.2, 0.8)
grid <- expand.grid(arrest_cut = c(0.1, 0.15, 0.2, 0.25, 0.3), recovered_cut = c(0.7, 0.75, 0.8, 0.85, 0.9))
tabE <- bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  cl <- cls_of(kin$od100_rel, grid$arrest_cut[i], grid$recovered_cut[i])
  data.frame(arrest_cut = grid$arrest_cut[i], recovered_cut = grid$recovered_cut[i], arrest = sum(cl == "arrest"),
             partial = sum(cl == "partial"), delayed_recovered = sum(cl == "delayed, recovered"),
             changed_vs_primary = sum(cl != base_cls))
}))
stab <- data.frame(compound = kin$compound, od100_rel = round(kin$od100_rel, 3), class_primary = base_cls,
                   same_class_pct = sapply(seq_len(nrow(kin)), function(j) 100 * mean(sapply(seq_len(nrow(grid)), function(i)
                     cls_of(kin$od100_rel[j], grid$arrest_cut[i], grid$recovered_cut[i]) == base_cls[j]))))
print(tabE); print(stab %>% arrange(same_class_pct))
write.csv(tabE, file.path(TAB, "r2_E_kinetic_cutoffs.csv"), row.names = FALSE)
write.csv(stab, file.path(TAB, "r2_E_kinetic_class_stability.csv"), row.names = FALSE)

## ---- (F) duplicated compounds and same-drug pairs ------------------------------------------------------
per_run <- nb_prim %>% filter(unit_type == "compound") %>% group_by(unit) %>%
  summarise(rel_by_run = paste(sprintf("%.2f", y[order(rep_num)]), collapse = "; "), .groups = "drop")
dups <- cmp %>% group_by(compound) %>% filter(n() > 1) %>% arrange(compound, layout) %>% mutate(copy = row_number()) %>% ungroup() %>%
  left_join(per_run, by = "unit")
dpairs <- dups %>% select(compound, copy, layout, position, mean_rel, fdr, call, rel_by_run) %>%
  pivot_wider(names_from = copy, values_from = c(layout, position, mean_rel, fdr, call, rel_by_run)) %>%
  mutate(abs_difference = abs(mean_rel_1 - mean_rel_2), same_well = substr(position_1, 3, 5) == substr(position_2, 3, 5),
         concordant_call = call_1 == call_2)
print(dpairs %>% select(compound, layout_1, position_1, mean_rel_1, fdr_1, layout_2, position_2, mean_rel_2, fdr_2, abs_difference) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())
## same active ingredient under different names (salt forms, racemate / enantiomer), found by name
## normalization and checked by hand
stem <- function(x) {
  x <- tolower(x); x <- gsub("\\(.*?\\)", " ", x)
  x <- gsub("\\b(hydrochloride|dihydrochloride|hydrobromide|sulfate|sulphate|nitrate|mesylate|maleate|fumarate|tartrate|citrate|succinate|acetate|phosphate|lactate|tosylate|bromide|chloride|dichloride|iodide|sodium|disodium|potassium|calcium|hydrate|monohydrate|dihydrate|salt|ethanolamine|base|free|hemisulfate|hemifumarate|methylbromide|methylsulfate|hyclate|pamoate|oxalate|malate|gluconate|dl|l|d|s|r)\\b", " ", x)
  gsub("[^a-z0-9]", "", x)
}
cmp$stem <- stem(cmp$compound)
rel_pairs <- cmp %>% group_by(stem) %>% filter(n_distinct(compound) > 1) %>% ungroup() %>%
  select(stem, compound, layout, position, mean_rel, fdr, call) %>% arrange(stem, layout)
manual <- data.frame(stem = "methotrexate", compound = c("Methotrexate", "Amethopterin (R,S)"))
rel_pairs <- bind_rows(rel_pairs, cmp %>% filter(compound %in% manual$compound) %>% mutate(stem = "methotrexate") %>%
                         select(stem, compound, layout, position, mean_rel, fdr, call)) %>% distinct()
print(rel_pairs %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())
write.csv(dpairs, file.path(TAB, "r2_F_duplicate_pairs.csv"), row.names = FALSE)
write.csv(rel_pairs, file.path(TAB, "r2_F_same_drug_pairs.csv"), row.names = FALSE)

## ---- (G) AUC windows side by side ---------------------------------------------------------------------
a100 <- sens$auc100 %>% filter(unit_type == "compound") %>% select(unit, mean_rel_100 = mean_rel, fdr_100 = fdr, call_100 = call)
win <- cmp %>% select(unit, compound, layout, position, mean_rel_60 = mean_rel, fdr_60 = fdr, call_60 = call) %>%
  left_join(a100, by = "unit") %>% left_join(kin %>% select(unit, kinetic_class), by = "unit")
cat(sprintf("windows: called 0-60 h %d, 0-100 h %d, both %d, only 0-100 h: %s\n", sum(win$call_60), sum(win$call_100),
            sum(win$call_60 & win$call_100), paste(win$compound[win$call_100 & !win$call_60], collapse = "; ")))
cat(sprintf("Spearman correlation of mean AUC_rel between windows (all library units): %.3f\n",
            cor(win$mean_rel_60, win$mean_rel_100, method = "spearman")))
write.csv(win %>% filter(call_60 | call_100 | fdr_60 < 0.1 | fdr_100 < 0.1) %>% arrange(mean_rel_60), file.path(TAB, "r2_G_windows.csv"), row.names = FALSE)
R2$win <- win

## ---- (H) well-position correction and active compounds at the same position ---------------------------
## (1) how many candidate actives share a well position across layouts
act <- cmp %>% mutate(well = substr(position, 3, 5)) %>% group_by(well) %>%
  summarise(n_layouts = n(), n_hits = sum(call), n_lt08 = sum(mean_rel < 0.8), .groups = "drop")
cat(sprintf("well positions with >= 2 hits: %d (max %d of 19 layouts); with >= 2 units below 0.8: %d (max %d)\n",
            sum(act$n_hits >= 2), max(act$n_hits), sum(act$n_lt08 >= 2), max(act$n_lt08)))
## (2) correction re-estimated without candidate actives (units with mean AUC_rel < 0.8 or FDR < 0.2)
excl_units <- cmp$unit[cmp$mean_rel < 0.8 | cmp$fdr < 0.2]
nb_unc <- normalize_runs(ws_all, "bscore12_nofloor")
wc_excl <- function(nb, excl) {
  nb$wbias <- NA_real_
  for (w in unique(nb$well_idx)) {
    iw <- which(nb$well_idx == w)
    for (L in unique(nb$layout[iw])) {
      tgt <- iw[nb$layout[iw] == L]; src <- iw[nb$layout[iw] != L & !nb$unit[iw] %in% excl]
      nb$wbias[tgt] <- median(nb$y[src] - 1, na.rm = TRUE)
    }
  }
  nb$y <- pmax(nb$y - nb$wbias, 0); nb
}
rex <- fit_units(wc_excl(nb_unc, excl_units))
## (3) stress test: inhibition (AUC_rel 0.1) planted at the same position in k of the other 18 layouts
bg <- sample(cmp$unit[!cmp$call & cmp$mean_rel > 0.9], 300)
stress <- bind_rows(lapply(c(1, 2, 3, 6, 9), function(k) {
  bind_rows(lapply(bg, function(u) {
    i_u <- which(nb_unc$unit == u); w <- nb_unc$well_idx[i_u[1]]; L <- nb_unc$layout[i_u[1]]
    oth <- which(nb_unc$well_idx == w & nb_unc$layout != L)
    Ls <- sample(setdiff(unique(nb_unc$layout[oth]), L), k)
    yo <- nb_unc$y[oth]; yo[nb_unc$layout[oth] %in% Ls] <- 0.1
    b0 <- median(nb_unc$y[oth] - 1); b1 <- median(yo - 1)
    data.frame(k = k, unit = u, shift = mean(pmax(nb_unc$y[i_u] - b1, 0)) - mean(pmax(nb_unc$y[i_u] - b0, 0)))
  }))
})) %>% group_by(k) %>% summarise(median_shift = median(shift), p95_shift = quantile(shift, 0.95), max_shift = max(shift), .groups = "drop")
tabH <- bind_rows(summ_fit(prim, "Primary"), summ_fit(rex, "Well correction estimated without candidate actives"))
print(tabH); print(stress)
write.csv(tabH %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_H_wellcorrection_actives.csv"), row.names = FALSE)
write.csv(stress %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_H_stress_test.csv"), row.names = FALSE)
write.csv(act, file.path(TAB, "r2_H_actives_per_position.csv"), row.names = FALSE)

## ---- (I) curve-shape flags for optical or precipitation artefacts -----------------------------------------
## Features computed on the raw OD600 curve of every well over 0-100 h:
##   early_excess : max over t <= 10 h of [g(t) - plate median g(t) of library wells], g = OD - OD(t0);
##                  growth is negligible in the first hours, so an early rise above the plate is
##                  turbidity or colour rather than growth (precipitation of the compound, for example)
##   post_peak_decline : 1 - g(100 h) / max g, for wells whose g reached 0.1 (a fall of the signal
##                  after its maximum: colour fading, lysis, settling or flocculation)
##   od0_excess   : the t = 0 absorbance screen of the first revision (unchanged)
## Threshold for each curve feature: the 99.5th percentile over the 960 DMSO control wells; a unit is
## flagged when at least one of its plate-runs exceeds it. The same rule applied to the 304 mock
## compounds gives the false-flag rate. Flags are not exclusions; flagged hits are reported separately.
dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(tt = round(time_h)) %>% arrange(run_id, well_idx, time_h) %>%
  group_by(run_id, well_idx) %>% mutate(g = od - od[1]) %>% ungroup()
pmed <- dat %>% filter(!is_control) %>% group_by(run_id, tt) %>% summarise(pg = median(g), .groups = "drop")
feat <- dat %>% left_join(pmed, by = c("run_id", "tt")) %>% group_by(run_id, well_idx, is_control) %>%
  summarise(early_excess = max((g - pg)[tt <= 10]), gmax = max(g),
            post_peak_decline = ifelse(max(g) > 0.1, 1 - g[length(g)] / max(g), NA_real_), .groups = "drop") %>%
  left_join(ws_all %>% select(run_id, well_idx, unit, unit_type), by = c("run_id", "well_idx"))
THR <- c(early_excess = unname(quantile(feat$early_excess[feat$is_control], 0.995)),
         post_peak_decline = unname(quantile(feat$post_peak_decline[feat$is_control], 0.995, na.rm = TRUE)))
uf <- feat %>% group_by(unit, unit_type) %>%
  summarise(early_excess_max = max(early_excess), early_runs = sum(early_excess > THR[["early_excess"]]),
            decline_max = suppressWarnings(max(post_peak_decline, na.rm = TRUE)),
            decline_runs = sum(post_peak_decline > THR[["post_peak_decline"]], na.rm = TRUE), .groups = "drop") %>%
  mutate(decline_max = ifelse(is.finite(decline_max), decline_max, NA),
         flag_early = early_runs >= 1, flag_decline = decline_runs >= 1)
od0 <- read.csv(file.path(TAB, "primary_compound_results.csv")) %>% select(unit, od0_excess, optical_flag)
uf <- uf %>% left_join(od0, by = "unit") %>% mutate(optical_flag = optical_flag %in% TRUE,
  any_flag = flag_early | flag_decline | optical_flag) %>% left_join(prim %>% select(unit, compound, layout, position, mean_rel, fdr, call), by = "unit")
## position-dependent calls: hits that are not called without positional correction (plate median)
pm_calls <- sens$plate_median$unit[sens$plate_median$call]
uf$position_dependent <- uf$call & !uf$unit %in% pm_calls
mf <- uf %>% filter(unit_type == "mock")
tabI <- data.frame(feature = c("early_excess", "post_peak_decline", "t0 absorbance (od0)", "any"),
                   threshold = c(THR[["early_excess"]], THR[["post_peak_decline"]], 0.05, NA),
                   mock_flagged = c(sum(mf$flag_early), sum(mf$flag_decline), 0, sum(mf$flag_early | mf$flag_decline)),
                   mock_units = nrow(mf),
                   library_flagged = c(sum(uf$flag_early[uf$unit_type == "compound"]), sum(uf$flag_decline[uf$unit_type == "compound"]),
                                       sum(uf$optical_flag), sum(uf$any_flag[uf$unit_type == "compound"])),
                   hits_flagged = c(sum(uf$flag_early & uf$call), sum(uf$flag_decline & uf$call), sum(uf$optical_flag & uf$call),
                                    sum(uf$any_flag & uf$call)))
tabI$mock_flag_rate_pct <- 100 * tabI$mock_flagged / tabI$mock_units
print(tabI)
fh <- uf %>% filter(call) %>% arrange(mean_rel) %>% select(compound, layout, position, mean_rel, early_excess_max, early_runs, decline_max, decline_runs,
                                                          od0_excess, optical_flag, flag_early, flag_decline, position_dependent, any_flag)
print(fh %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())
## zaltoprofen: late signal relative to its own row (row A) in each plate-run
zrow <- dat %>% select(-any_of(c("compound", "position"))) %>% left_join(ws_all %>% select(run_id, well_idx, unit, compound), by = c("run_id", "well_idx")) %>%
  filter(layout == 18, !is_control, row == "A", tt %in% c(60, 100)) %>% group_by(run_id, tt) %>%
  summarise(zalto = g[compound == "Zaltoprofen"], row_median = median(g[compound != "Zaltoprofen"]),
            plate_median = NA_real_, .groups = "drop") %>%
  left_join(pmed %>% filter(tt %in% c(60, 100)), by = c("run_id", "tt")) %>% mutate(plate_median = pg) %>% select(-pg)
print(zrow %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())
write.csv(tabI %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_I_artefact_flags_summary.csv"), row.names = FALSE)
write.csv(uf %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_I_artefact_flags_units.csv"), row.names = FALSE)
write.csv(zrow %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "r2_I_zaltoprofen_row.csv"), row.names = FALSE)
R2$flags <- uf; R2$feat <- feat; R2$THR <- THR; R2$thr_draws <- bind_rows(thr_draws); R2$stress <- stress
saveRDS(R2, file.path(OUT, "data/r2_robustness.rds"))
cat("done\n")
