## =============================================================================
## 07_spikein.R  -  PLOS ONE revision
## Spike-in benchmark on the REAL growth curves (pipeline-independent truth).
## In each iteration 20 background compound units (~1.3%) are chosen at random and a
## known effect is imposed on their baseline-subtracted trajectory g(t) in every
## plate-run in which they were measured:
##   amplitude : g'(t) = (1 - I) g(t),                I ~ U(0.05, 0.95)
##   lag       : g'(t) = g(t - D) (0 for t < D),       D ~ U(2, 40) h
##   rate      : g'(t) = g(s t),                       s ~ U(0.25, 0.95)
## All per-well statistics are recomputed for the spiked wells, every statistic is
## normalized with the revised procedure and tested with the revised model; for AUC60 the
## competing hit-calling methods are also applied. Background units = compound units not
## called (and with mean AUC_rel >= 0.8) in the un-spiked primary analysis.
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
N_PER_TYPE <- if (length(args)) as.integer(args[1]) else 40
N_CORES <- if (length(args) > 1) as.integer(args[2]) else 12
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")

dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5")
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col),
                       sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound")) %>% arrange(run_id, well_idx)
curves <- dat %>% arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>%
  summarise(t = list(time_h), od = list(od), .groups = "drop")
key <- paste(curves$run_id, curves$well_idx)

## ---- base statistics for every well (cached) ---------------------------------------------
f_base <- file.path(OUT, "data/well_stats_all.rds")
if (!file.exists(f_base)) {
  library(parallel); cl <- makeCluster(N_CORES)
  clusterEvalQ(cl, { source("Continuacion_2026/Revision_PLOSONE/R/functions.R"); NULL })
  st <- parLapply(cl, seq_len(nrow(curves)), function(i, curves) well_stats(curves$t[[i]], curves$od[[i]]), curves = curves)
  stopCluster(cl)
  base <- bind_cols(curves[, c("run_id", "well_idx")], as.data.frame(do.call(rbind, st)))
  saveRDS(base, f_base)
}
base <- readRDS(f_base)
STATS <- c("auc60", "auc100", "auc_l", "k", "r", "mu_max", "lag", "t_thr", "od60")
ws <- ws %>% select(-any_of(c("auc60", "auc100", "od60", "od100"))) %>%
  left_join(base, by = c("run_id", "well_idx"))
cat(sprintf("logistic fit failures: %d of %d wells\n", sum(is.na(ws$k)), nrow(ws)))

prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
excl <- prim$unit[prim$unit_type == "compound" & (prim$call | prim$mean_rel < 0.8 | prim$compound %in% leg$unit[leg$call_legacy])]
background <- setdiff(prim$unit[prim$unit_type == "compound"], excl)
cat(sprintf("background units available for spiking: %d\n", length(background)))

spike_curve <- function(t, od, type, par) {
  g <- pmax(od - od[1], 0)
  g2 <- switch(type,
    amplitude = (1 - par) * g,
    lag  = approx(t, g, xout = t - par, rule = 2)$y * (t >= par),
    rate = approx(t, g, xout = t * par, rule = 2)$y)
  od[1] + g2
}

one_iter <- function(it, type) {
  set.seed(10000 + it + 1000 * match(type, c("amplitude", "lag", "rate")))
  units <- sample(background, 20)
  par <- switch(type, amplitude = runif(20, 0.05, 0.95), lag = runif(20, 2, 40), rate = runif(20, 0.25, 0.95))
  w <- ws
  sp <- which(w$unit %in% units)
  for (i in sp) {
    ci <- match(paste(w$run_id[i], w$well_idx[i]), key)
    pp <- par[match(w$unit[i], units)]
    od2 <- spike_curve(curves$t[[ci]], curves$od[[ci]], type, pp)
    s <- well_stats(curves$t[[ci]], od2)
    w[i, names(s)] <- as.list(s)
  }
  realized <- w[sp, ] %>% mutate(par = par[match(unit, units)]) %>%
    left_join(ws[sp, ] %>% select(run_id, well_idx, auc60_0 = auc60, auc100_0 = auc100), by = c("run_id", "well_idx")) %>%
    group_by(unit) %>% summarise(par = par[1], I60 = 1 - mean(auc60) / mean(auc60_0),
                                 I100 = 1 - mean(auc100) / mean(auc100_0), .groups = "drop")
  out <- list()
  ## (a) every statistic through the revised procedure
  for (stt in STATS) {
    w$val_tmp <- w[[stt]]
    nb <- normalize_runs(w, "bscore12_wc", val = "val_tmp") %>%
      group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
    rc <- limma_units(nb %>% filter(unit_type == "compound", unit %in% c(units, background)) %>% select(unit, rep_slot, y))
    rc$truth <- rc$unit %in% units
    out[[stt]] <- data.frame(type = type, iter = it, stat = stt, method = "revised_FDR",
      auroc = as.numeric(pROC::auc(pROC::roc(rc$truth, -log10(rc$p), quiet = TRUE, direction = "<"))),
      unit = rc$unit[rc$truth], called = (rc$fdr < 0.05)[rc$truth],
      n_bg_called = sum(rc$fdr[!rc$truth] < 0.05))
  }
  ## (b) competing hit-calling methods on AUC60
  meth <- run_methods(w %>% select(layout, rep_num, run_id, well_idx, row, col, is_control, auc60, unit, unit_type),
                      do_legacy = TRUE)
  for (m in names(meth)) {
    d <- meth[[m]] %>% filter(unit %in% c(units, background)); d$truth <- d$unit %in% units
    out[[paste0("m_", m)]] <- data.frame(type = type, iter = it, stat = "auc60", method = m,
      auroc = as.numeric(pROC::auc(pROC::roc(d$truth, d$score, quiet = TRUE, direction = "<"))),
      unit = d$unit[d$truth], called = d$call[d$truth], n_bg_called = sum(d$call[!d$truth]))
  }
  bind_rows(out) %>% left_join(realized, by = "unit")
}

## run_methods() is defined in 06_simulation.R; load its definition without running it
src <- readLines("Continuacion_2026/Revision_PLOSONE/R/06_simulation.R")
a <- grep("^run_methods <- function", src); b <- grep("^score_methods <- function", src) - 1
eval(parse(text = src[a:b]))

library(parallel)
cl <- makeCluster(N_CORES)
clusterEvalQ(cl, { source("Continuacion_2026/Revision_PLOSONE/R/functions.R"); NULL })
clusterExport(cl, c("ws", "curves", "key", "background", "STATS", "spike_curve", "one_iter", "run_methods"))
jobs <- expand.grid(it = seq_len(N_PER_TYPE), type = c("amplitude", "lag", "rate"), stringsAsFactors = FALSE)
t0 <- Sys.time()
res <- parLapply(cl, seq_len(nrow(jobs)), function(j, jobs) one_iter(jobs$it[j], jobs$type[j]), jobs = jobs)
stopCluster(cl)
cat(sprintf("spike-in: %d iterations in %.1f min\n", nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
res <- bind_rows(res)
saveRDS(res, file.path(OUT, "data/spikein_results.rds"))

## ---- summaries --------------------------------------------------------------------------
it_lvl <- res %>% group_by(type, iter, stat, method) %>%
  summarise(auroc = auroc[1], sens = mean(called, na.rm = TRUE), bg = n_bg_called[1], .groups = "drop")
s1 <- it_lvl %>% group_by(type, stat, method) %>%
  summarise(auroc_sd = sd(auroc), auroc = mean(auroc), sensitivity = mean(sens), bg_calls = mean(bg), .groups = "drop")
write.csv(s1 %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "spikein_summary.csv"), row.names = FALSE)
print(as.data.frame(s1 %>% filter(method == "revised_FDR") %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
print(as.data.frame(s1 %>% filter(stat == "auc60") %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
## sensitivity by realized AUC60 reduction (bins), AUC60 statistic
bins <- res %>% filter(stat == "auc60") %>%
  mutate(bin = cut(I60, c(-Inf, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, Inf))) %>%
  group_by(type, method, bin) %>% summarise(n = n(), sens = mean(called, na.rm = TRUE), .groups = "drop")
write.csv(bins %>% mutate(sens = round(sens, 3)), file.path(TAB, "spikein_sensitivity_by_effect.csv"), row.names = FALSE)
