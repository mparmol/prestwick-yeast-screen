## =============================================================================
## 02_primary_analysis.R  -  PLOS ONE revision
## Revised primary analysis:
##   * all recorded plate-runs (60 distinct; the file "placa 1 rep 5" is a
##     180-degree-rotated copy of run 1 of layout 1 and is discarded as duplicate)
##   * AUC on [0, 60 h] of the t0-subtracted, zero-floored trajectory
##   * positional correction by additive median polish on the FULL 8 x 12 plate
##     (control columns included), AUC_rel = 1 + residual / overall, floored at 0
##   * experimental unit = plate-run; per test unit (compound well position),
##     one value per plate-run -> empirical-Bayes moderated one-sample t (limma)
##     of AUC_rel - 1; BH-FDR over all compound units
##   * hit = BH-FDR < 0.05 AND |mean AUC_rel - 1| >= 0.20
##   * mock compounds: the 16 control positions of each layout, analysed with the
##     identical procedure, give a real-data null
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"
TAB <- file.path(OUT, "output/tables")
FDR_T <- 0.05; DELTA <- 0.20

ws_all <- readRDS(file.path(OUT, "data/well_summary.rds"))
ws_all <- ws_all %>% filter(run_id != "L01_r5")
ws_all <- ws_all %>% group_by(layout) %>%
  mutate(rep_slot = dense_rank(rep_num)) %>% ungroup() %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col),
                       sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound"))

## ---- core analysis function ------------------------------------------------------
## Compound units are fitted on their own (limma; BH over compound units). The 16 control
## positions of each layout ("mock compounds", DMSO only) are put through the identical
## procedure in a separate fit (null calibration) and, in addition, embedded among the
## compound units (BH over compounds + mock units) to count how many null units would have
## been called had they been compounds.
analyse <- function(ws, value = "auc60", norm = "bscore12_wc", label = "primary") {
  nb <- normalize_runs(ws, norm, val = value)
  if (norm %in% c("ctrl_median", "bscore10_ctrl", "plate_median", "medoid")) nb$y <- pmax(nb$y, 0)
  nb <- nb %>% group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  info <- nb %>% distinct(unit, unit_type, layout, compound, position, row, col)
  fit_set <- function(d) limma_units(d %>% select(unit, rep_slot, y)) %>% left_join(info, by = "unit")
  rc <- fit_set(nb %>% filter(unit_type == "compound"))
  rm <- fit_set(nb %>% filter(unit_type == "mock"))
  re <- fit_set(nb)
  rc$fdr_embedded <- re$fdr[match(rc$unit, re$unit)]
  rm$fdr_embedded <- re$fdr[match(rm$unit, re$unit)]
  res <- bind_rows(rc, rm)
  res$call <- res$fdr < FDR_T & abs(res$mean_rel - 1) >= DELTA
  res$call_embedded <- res$fdr_embedded < FDR_T & abs(res$mean_rel - 1) >= DELTA
  res$call_dir <- ifelse(res$call, ifelse(res$mean_rel < 1, "inhibitor", "enhancer"), "none")
  res$label <- label
  attr(res, "wells") <- nb
  res
}

## ---- primary --------------------------------------------------------------------------
prim <- analyse(ws_all, label = "primary")
nb_prim <- attr(prim, "wells")
saveRDS(nb_prim, file.path(OUT, "data/wells_primary_normalized.rds"))
cmp <- prim %>% filter(unit_type == "compound")
mck <- prim %>% filter(unit_type == "mock")
cat(sprintf("Primary: %d plate-runs, %d layouts, %d compound units (%d unique names), %d mock units\n",
            n_distinct(nb_prim$run_id), n_distinct(nb_prim$layout), nrow(cmp),
            n_distinct(cmp$compound), nrow(mck)))
cat(sprintf("limma prior df = %.1f ; residual SD (median posterior) = %.3f\n",
            median(cmp$df_total - cmp$n_rep + 1), sqrt(median(cmp$s2_post))))
cat(sprintf("FDR<0.05: %d ; FDR<0.05 & |effect|>=0.2: %d (inhib %d, enh %d)\n",
            sum(cmp$fdr < FDR_T), sum(cmp$call), sum(cmp$call_dir == "inhibitor"),
            sum(cmp$call_dir == "enhancer")))
cat(sprintf("Mock units: raw p<0.05 = %d/%d (%.1f%%); p<0.01 = %.1f%%; own-fit FDR<0.05 = %d; embedded FDR<0.05 = %d; |effect|>=0.2 = %d; embedded calls = %d\n",
            sum(mck$p < 0.05), nrow(mck), 100 * mean(mck$p < 0.05), 100 * mean(mck$p < 0.01),
            sum(mck$fdr < FDR_T), sum(mck$fdr_embedded < FDR_T), sum(abs(mck$mean_rel - 1) >= DELTA),
            sum(mck$call_embedded)))
cat(sprintf("Compound units embedded calls = %d\n", sum(cmp$call_embedded)))
cat(sprintf("Mock |mean-1|: 99th pct = %.3f ; max = %.3f ; SD of mock means = %.3f\n",
            quantile(abs(mck$mean_rel - 1), 0.99), max(abs(mck$mean_rel - 1)), sd(mck$mean_rel)))
hits <- cmp %>% filter(call) %>% arrange(mean_rel)
print(hits %>% select(compound, layout, position, n_rep, mean_rel, t, p, fdr) %>%
        mutate(across(c(mean_rel, t), ~ round(.x, 3))), row.names = FALSE)

## ---- per-run means and SDs for the hit table --------------------------------------------
per_rep <- nb_prim %>% filter(unit_type == "compound") %>%
  group_by(unit) %>% summarise(rel_by_run = paste(sprintf("%.2f", y[order(rep_num)]), collapse = "; "),
                               sd_rel = sd(y), .groups = "drop")
cmp <- cmp %>% left_join(per_rep, by = "unit")

## ---- optical-interference screen (t0 OD600) ---------------------------------------------
od0 <- nb_prim %>% group_by(run_id) %>%
  mutate(od0_ex = od0 - median(od0[is_control]),
         od0_mad = mad(od0[is_control])) %>% ungroup() %>%
  group_by(unit) %>% summarise(od0_excess = median(od0_ex), od0_z = median(od0_ex / od0_mad),
                               .groups = "drop")
cmp <- cmp %>% left_join(od0, by = "unit") %>%
  mutate(optical_flag = od0_excess > 0.05 & od0_z > 5)
cat("Optical-interference flags (t0 OD600 excess > 0.05 and > 5 MAD of controls):\n")
print(cmp %>% filter(optical_flag) %>% select(compound, layout, od0_excess, od0_z, mean_rel, fdr, call) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)

## ---- duplicated compounds: internal replication --------------------------------------------
dups <- cmp %>% group_by(compound) %>% filter(n() > 1) %>% ungroup() %>%
  select(compound, layout, position, mean_rel, fdr, call) %>% arrange(compound)
cat("Compounds present on two layouts:\n"); print(dups %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)

## ---- sensitivity analyses ------------------------------------------------------------------
inv <- read.csv(file.path(TAB, "run_inventory.csv"))
sel51 <- inv$run_id[inv$used_original & !inv$layout %in% c(1, 18)]
sel57 <- inv$run_id[inv$used_original]
ctrl_sd <- nb_prim %>% filter(is_control) %>% group_by(run_id) %>% summarise(sd = sd(y))
qc_fail <- ctrl_sd$run_id[ctrl_sd$sd > 0.15]
sens <- list(
  primary         = prim,
  submitted_51    = analyse(ws_all %>% filter(run_id %in% sel51), label = "submitted_51"),
  submitted_57    = analyse(ws_all %>% filter(run_id %in% sel57), label = "submitted_57"),
  qc_ctrlSD015    = analyse(ws_all %>% filter(!run_id %in% qc_fail), label = "qc_ctrlSD015"),
  auc100          = analyse(ws_all, value = "auc100", label = "auc100"),
  no_wellcorr     = analyse(ws_all, norm = "bscore12_plate", label = "no_wellcorr"),
  ctrl_median     = analyse(ws_all, norm = "ctrl_median", label = "ctrl_median"),
  bscore10_ctrl   = analyse(ws_all, norm = "bscore10_ctrl", label = "bscore10_ctrl"),
  plate_median    = analyse(ws_all, norm = "plate_median", label = "plate_median"))
cat("QC-failing runs (corrected control SD > 0.15):", paste(qc_fail, collapse = ", "), "\n")
prim_hits <- cmp$unit[cmp$call]
sens_tab <- bind_rows(lapply(names(sens), function(nm) {
  r <- sens[[nm]] %>% filter(unit_type == "compound")
  h <- r$unit[r$call]
  ## overlap only among units tested in both analyses
  common <- intersect(r$unit, cmp$unit)
  ph <- intersect(prim_hits, common)
  data.frame(analysis = nm, runs = n_distinct(attr(sens[[nm]], "wells")$run_id),
             units_tested = nrow(r), calls = length(h),
             primary_calls_testable = length(ph),
             recovered_primary = length(intersect(h, ph)),
             new_calls = length(setdiff(h, ph)),
             mock_p05_pct = round(100 * mean(sens[[nm]]$p[sens[[nm]]$unit_type == "mock"] < 0.05), 1))
}))
print(sens_tab, row.names = FALSE)
write.csv(sens_tab, file.path(TAB, "sensitivity_analyses.csv"), row.names = FALSE)
saveRDS(sens, file.path(OUT, "data/sensitivity_results.rds"))

write.csv(cmp %>% arrange(p), file.path(TAB, "primary_compound_results.csv"), row.names = FALSE)
write.csv(mck %>% arrange(p), file.path(TAB, "primary_mock_results.csv"), row.names = FALSE)
saveRDS(prim, file.path(OUT, "data/primary_results.rds"))
cat("done\n")
