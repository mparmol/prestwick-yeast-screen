## =============================================================================
## 06_simulation.R  -  PLOS ONE revision
## Data-calibrated Monte Carlo simulation of the whole screen, replacing the submitted
## simulation (which planted 6% hits, used an un-removable row x column interaction,
## had no between-run variance and used a proxy rather than the actual calling rule).
##
## Generative model (per plate-run r of layout l, well (i,j)):
##   AUC = G_r * (1 + a_r[i] + b_r[j] + w[i,j] + c_l[i,j]) * (1 - I_u) * (1 + e)
##   G_r          run growth level, resampled from the 60 real run medians
##   a_r, b_r     row and column effects (fraction of G), resampled as whole vectors
##                from the median polish of the 60 real plate-runs
##   w[i,j]       well-position bias common to all layouts (real estimate)
##   c_l[i,j]     layout-specific, run-consistent well offset ~ N(0, s_c); s_c set
##                separately for control-column and compound positions from the data
##   I_u          true inhibition of unit u: 0 for nulls; for true hits (rate 1.3%)
##                I ~ Uniform(0, 1), with run-to-run jitter estimated from real hits
##   e            residual noise resampled from the real run's bulk residuals
## (R2) Added: hybrid methods (B-score / robust z / control median + moderated t + 20% floor),
##      oracle matched-FDR operating points and a scenario grid (hit rate, offset variance,
##      number of plate-runs, non-additive edge effect, unseen well-position bias).
## Methods: legacy ANOVA, legacy LMM, legacy ANOVA ∩ LMM (first-analysis rule, exact),
##          single reference well + per-layout ANOVA without FDR (preliminary analysis),
##          revised (with / without well correction, with / without effect threshold),
##          classical B-score |B| >= 3, cellHTS2-type robust z |z| >= 3, SSMD >= 3.
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
N_ITER <- 200
N_CORES <- 14
DO_LEGACY_GRID <- TRUE
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")

## ---- calibration from the real data ----------------------------------------------------
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>% arrange(run_id, well_idx)
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
nbw <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))
hit_units <- prim$unit[prim$unit_type == "compound" & (prim$fdr < 0.2 | prim$mean_rel < 0.8)]
runs <- unique(ws$run_id)
cal_runs <- lapply(runs, function(r) {
  d <- ws %>% filter(run_id == r) %>% arrange(well_idx)
  mp <- medpolish(as_plate(d$auc60), trace.iter = FALSE)
  res <- from_plate(mp$residuals) / mp$overall
  u <- nbw$unit[match(paste(r, d$well_idx), paste(nbw$run_id, nbw$well_idx))]
  bulk <- res[!(u %in% hit_units) & abs(res) < 0.3]
  list(G = mp$overall, a = mp$row / mp$overall, b = mp$col / mp$overall, resid = bulk)
})
wb <- nbw %>% group_by(well_idx) %>% summarise(w = median(wbias)) %>% arrange(well_idx) %>% pull(w)
## run-consistent unit offsets (after correction): var(unit mean) - mean(within var)/n
uu <- nbw %>% filter(!unit %in% hit_units) %>% group_by(unit, unit_type) %>%
  summarise(m = mean(y), v = var(y), n = n(), .groups = "drop")
s_c <- uu %>% group_by(unit_type) %>% summarise(s = sqrt(max(0, var(m) - mean(v / n))))
S_C_CTRL <- s_c$s[s_c$unit_type == "mock"]; S_C_CMPD <- s_c$s[s_c$unit_type == "compound"]
## run-to-run jitter of true effects: SD of y across runs for called hits vs their mean
hh <- nbw %>% filter(unit %in% prim$unit[prim$call]) %>% group_by(unit) %>%
  summarise(m = mean(y), s = sd(y), .groups = "drop")
jit <- lm(s ~ 0 + I(m * (1 - m)), data = hh)
JIT_K <- unname(coef(jit))
cat(sprintf("calibration: s_c(control positions) = %.4f ; s_c(compound positions) = %.4f ; hit jitter k = %.3f\n",
            S_C_CTRL, S_C_CMPD, JIT_K))
cat(sprintf("run growth levels: median %.1f (range %.1f-%.1f); bulk residual SD median %.3f\n",
            median(sapply(cal_runs, `[[`, "G")), min(sapply(cal_runs, `[[`, "G")),
            max(sapply(cal_runs, `[[`, "G")), median(sapply(cal_runs, function(x) sd(x$resid)))))
design <- ws %>% distinct(layout, run_id, rep_num) %>% group_by(layout) %>% summarise(n_runs = n())
CAL <- list(runs = cal_runs, wb = wb, S_C_CTRL = S_C_CTRL, S_C_CMPD = S_C_CMPD, JIT_K = JIT_K,
            design = design, HIT_RATE = 0.013)
saveRDS(CAL, file.path(OUT, "data/simulation_calibration.rds"))

## ---- one simulated screen ---------------------------------------------------------------
## SC: scenario (R2). hit_rate: proportion of compound wells with a planted effect;
## off_mult: multiplier of the SDs of the layout-specific offsets; n_runs: plate-runs per
## layout (NA = as observed); edge_amp: maximum amplitude of a run-specific, non-additive
## edge effect (growth multiplied by 1 - A_r * exp(-d), d = distance in wells to the nearest
## plate edge, A_r ~ U(0, edge_amp)); wb_mode: "real" (well-position bias estimated from the
## data) or "permuted2x" (the real values permuted among positions of the same type and doubled,
## i.e. a bias that the data never showed).
SC_BASE <- list(name = "baseline", hit_rate = 0.013, off_mult = 1, n_runs = NA, edge_amp = 0, wb_mode = "real")
simulate_screen <- function(CAL, SC = SC_BASE) {
  idx <- 1:96; rr <- ceiling(idx / 12); cc <- (idx - 1) %% 12 + 1; is_ctrl <- cc %in% c(1, 12)
  dmin <- pmin(rr - 1, 8 - rr, cc - 1, 12 - cc); E <- exp(-dmin)
  design <- CAL$design; if (!is.na(SC$n_runs)) design$n_runs <- SC$n_runs
  wb <- CAL$wb
  if (SC$wb_mode == "permuted2x") {
    w2 <- wb; w2[is_ctrl] <- sample(wb[is_ctrl]); w2[!is_ctrl] <- sample(wb[!is_ctrl]); wb <- 2 * w2
  }
  out <- list(); truth <- list()
  for (l in design$layout) {
    nr <- design$n_runs[design$layout == l]
    c_l <- SC$off_mult * ifelse(is_ctrl, rnorm(96, 0, CAL$S_C_CTRL), rnorm(96, 0, CAL$S_C_CMPD))
    hit <- !is_ctrl & runif(96) < SC$hit_rate
    I <- ifelse(hit, runif(96), 0)
    truth[[l]] <- data.frame(layout = l, well_idx = idx, is_control = is_ctrl, I = I)
    for (k in seq_len(nr)) {
      cr <- CAL$runs[[sample(length(CAL$runs), 1)]]
      e <- sample(cr$resid, 96, replace = TRUE)
      Ik <- pmin(pmax(I + ifelse(hit, rnorm(96, 0, CAL$JIT_K * I * (1 - I)), 0), 0), 1)
      edge <- if (SC$edge_amp > 0) 1 - runif(1, 0, SC$edge_amp) * E else 1
      auc <- cr$G * (1 + cr$a[rr] + cr$b[cc] + wb + c_l) * edge * (1 - Ik) * (1 + e)
      out[[length(out) + 1]] <- data.frame(layout = l, rep_num = k, run_id = sprintf("S%02d_r%d", l, k),
                                           well_idx = idx, row = LETTERS[rr], col = cc,
                                           is_control = is_ctrl, auc60 = pmax(auc, 0))
    }
  }
  ws <- bind_rows(out)
  ws$unit <- ifelse(ws$is_control, sprintf("L%02d_ctrl_%d", ws$layout, ws$well_idx),
                    sprintf("L%02d_w%02d", ws$layout, ws$well_idx))
  ws$unit_type <- ifelse(ws$is_control, "mock", "compound")
  tr <- bind_rows(truth); tr$unit <- ifelse(tr$is_control, sprintf("L%02d_ctrl_%d", tr$layout, tr$well_idx),
                                            sprintf("L%02d_w%02d", tr$layout, tr$well_idx))
  list(ws = ws, truth = tr)
}

## ---- apply all methods ------------------------------------------------------------------
## Every method returns, per compound unit, a score (larger = stronger evidence of inhibition,
## used for AUROC and for the matched-FDR comparison) and its own call.
## (R2) Added the "hybrid" methods requested by the editor: the classical B-score, the plate
## robust z-score and the control-median normalization, each followed by the SAME
## replicate-level moderated t-test, BH-FDR < 0.05 and |effect| >= 20% floor as the revised
## procedure (effect measured on the relative scale of the same normalization).
run_methods <- function(ws, do_legacy = TRUE) {
  res <- list()
  rep_slot <- function(d) d %>% group_by(layout) %>% mutate(rep_slot = dense_rank(rep_num)) %>% ungroup()
  ## revised (with / without well correction)
  for (m in c("bscore12_wc", "bscore12_plate")) {
    nb <- rep_slot(normalize_runs(ws, m))
    rc <- limma_units(nb %>% filter(unit_type == "compound") %>% select(unit, rep_slot, y))
    rm <- limma_units(nb %>% filter(unit_type == "mock") %>% select(unit, rep_slot, y))
    tag <- ifelse(m == "bscore12_wc", "revised", "revised_noWC")
    res[[tag]] <- data.frame(unit = rc$unit, score = -rc$t,
                             call = rc$fdr < 0.05 & abs(rc$mean_rel - 1) >= 0.2)
    res[[paste0(tag, "_noDelta")]] <- data.frame(unit = rc$unit, score = -rc$t, call = rc$fdr < 0.05)
    if (m == "bscore12_wc") mock_p05 <- mean(rm$p < 0.05)
  }
  ## hybrid: control-median normalization + moderated t + floor
  cmn <- rep_slot(normalize_runs(ws, "ctrl_median")) %>% mutate(y = pmax(y, 0))
  lc <- limma_units(cmn %>% filter(unit_type == "compound") %>% select(unit, rep_slot, y))
  res$ctrl_median_mt <- data.frame(unit = lc$unit, score = -lc$t, call = lc$fdr < 0.05 & abs(lc$mean_rel - 1) >= 0.2)
  ## classical B-score (Brideau): mean over runs, |B| >= 3
  bsw <- rep_slot(normalize_runs(ws, "bscore_classic")) %>% filter(unit_type == "compound")
  bs <- bsw %>% group_by(unit) %>% summarise(s = mean(y), .groups = "drop")
  res$bscore_classic <- data.frame(unit = bs$unit, score = -bs$s, call = abs(bs$s) >= 3)
  ## hybrid: classical B-score + moderated t on the B-scores + floor on the relative effect
  brel <- normalize_runs(ws, "bscore10_rel") %>% filter(unit_type == "compound") %>% select(run_id, well_idx, rel = y)
  bsw <- bsw %>% left_join(brel, by = c("run_id", "well_idx"))
  lb <- limma_units(bsw %>% select(unit, rep_slot, y), null_value = 0)
  be <- bsw %>% group_by(unit) %>% summarise(e = mean(pmax(rel, 0)) - 1, .groups = "drop")
  lb$e <- be$e[match(lb$unit, be$unit)]
  res$bscore_mt <- data.frame(unit = lb$unit, score = -lb$t, call = lb$fdr < 0.05 & abs(lb$e) >= 0.2)
  ## cellHTS2-type: plate-median-based robust z, mean over runs, |z| >= 3
  rzw <- rep_slot(normalize_runs(ws, "rz_plate")) %>% filter(unit_type == "compound")
  rz <- rzw %>% group_by(unit) %>% summarise(s = mean(y), .groups = "drop")
  res$robust_z <- data.frame(unit = rz$unit, score = -rz$s, call = abs(rz$s) >= 3)
  ## hybrid: robust z + moderated t on z + floor on AUC / plate median
  prel <- normalize_runs(ws, "plate_median") %>% filter(unit_type == "compound") %>% select(run_id, well_idx, rel = y)
  rzw <- rzw %>% left_join(prel, by = c("run_id", "well_idx"))
  lz <- limma_units(rzw %>% select(unit, rep_slot, y), null_value = 0)
  ze <- rzw %>% group_by(unit) %>% summarise(e = mean(rel) - 1, .groups = "drop")
  lz$e <- ze$e[match(lz$unit, ze$unit)]
  res$robust_z_mt <- data.frame(unit = lz$unit, score = -lz$t, call = lz$fdr < 0.05 & abs(lz$e) >= 0.2)
  ## SSMD for replicated screens (Zhang 2011, method of moments) on control-median
  ## normalized values: SSMD = mean(d) / sd(d), d = AUC_rel - 1 ; |SSMD| >= 3
  cm <- cmn %>% filter(unit_type == "compound") %>%
    group_by(unit) %>% summarise(s = mean(y - 1) / sd(y - 1), .groups = "drop")
  res$ssmd <- data.frame(unit = cm$unit, score = -cm$s, call = abs(cm$s) >= 3)
  ## preliminary analysis: single reference well + per-layout ANOVA, raw p < 0.05
  md <- normalize_runs(ws, "medoid")
  pre <- md %>% filter(unit_type == "compound") %>% group_by(unit) %>% group_modify(function(d, k) {
    cc <- md %>% filter(layout == d$layout[1], is_control)
    g <- factor(c(rep("k", nrow(d)), rep("c", nrow(cc))))
    data.frame(p = anova(lm(c(d$y, cc$y) ~ g))$`Pr(>F)`[1], d = mean(d$y) - mean(cc$y))
  }) %>% ungroup()
  sgn <- function(p, d) -log10(p) * ifelse(d < 0, 1, -1)
  res$preliminary <- data.frame(unit = pre$unit, score = sgn(pre$p, pre$d), call = pre$p < 0.05)
  ## first-analysis (legacy) rule, exact
  if (do_legacy) {
    w2 <- ws %>% arrange(run_id, well_idx) %>% group_by(run_id) %>% group_modify(function(d, k) {
      m <- as_plate(d$auc60); mp <- medpolish(m[, 2:11], trace.iter = FALSE)
      d$auc_b <- from_plate(cbind(NA, m[, 2:11] - outer(mp$row, mp$col, "+"), NA)); d
    }) %>% ungroup()
    leg <- legacy_inference(w2 %>% filter(!is_control) %>% select(unit, layout, auc_b),
                            w2 %>% filter(is_control) %>% transmute(layout, auc = auc60))
    res$legacy_anova <- data.frame(unit = leg$unit, score = sgn(leg$p_anova, leg$d_anova), call = leg$fdr_anova < 0.05)
    res$legacy_lmm <- data.frame(unit = leg$unit, score = sgn(leg$p_lmm, leg$d_lmm), call = leg$fdr_lmm < 0.05)
    res$legacy_both <- data.frame(unit = leg$unit, score = sgn(pmax(leg$p_anova, leg$p_lmm), leg$d_anova),
                                  call = leg$call_legacy)
  }
  attr(res, "mock_p05") <- mock_p05
  res
}

score_methods <- function(res, truth) {
  tr <- truth %>% filter(!is_control)
  bins <- cut(tr$I, c(-Inf, 0, 0.2, 0.4, 0.6, 0.8, 1), labels = c("null", "0-20", "20-40", "40-60", "60-80", "80-100"))
  k_rev <- sum(res$revised$call %in% TRUE)
  bind_rows(lapply(names(res), function(m) {
    d <- res[[m]][match(tr$unit, res[[m]]$unit), ]
    called <- d$call %in% TRUE
    sens_bin <- tapply(called, bins, mean)
    auroc <- tryCatch(as.numeric(pROC::auc(pROC::roc(tr$I >= 0.2, d$score, quiet = TRUE, direction = "<"))),
                      error = function(e) NA)
    o05 <- oracle_fdr(d$score, tr$I == 0, tr$I >= 0.2, 0.05)
    o10 <- oracle_fdr(d$score, tr$I == 0, tr$I >= 0.2, 0.10)
    ok <- order(d$score, decreasing = TRUE)[seq_len(k_rev)]
    data.frame(method = m, n_true20 = sum(tr$I >= 0.2), n_called = sum(called),
               tp20 = sum(called & tr$I >= 0.2), fp_strict = sum(called & tr$I == 0),
               fp_below20 = sum(called & tr$I < 0.2),
               sens20 = mean(called[tr$I >= 0.2]),
               fdr_strict = if (sum(called)) sum(called & tr$I == 0) / sum(called) else 0,
               fdr20 = if (sum(called)) sum(called & tr$I < 0.2) / sum(called) else 0,
               auroc20 = auroc,
               sens_fdr05 = o05[["sens"]], k_fdr05 = o05[["k"]], thr_fdr05 = o05[["thr"]],
               sens_fdr10 = o10[["sens"]], k_fdr10 = o10[["k"]],
               sens_at_krev = if (k_rev) sum(tr$I[ok] >= 0.2) / max(1, sum(tr$I >= 0.2)) else 0,
               s_0_20 = sens_bin["0-20"], s_20_40 = sens_bin["20-40"], s_40_60 = sens_bin["40-60"],
               s_60_80 = sens_bin["60-80"], s_80_100 = sens_bin["80-100"],
               null_call_rate = mean(called[tr$I == 0]))
  }))
}

## ---- run -----------------------------------------------------------------------------
## Usage: Rscript 06_simulation.R main <n_iter>   (baseline scenario, all methods; Table 2, Fig 4)
##        Rscript 06_simulation.R grid <n_iter>   (scenario grid, R2; S14 Fig, S8 Table)
##        Rscript 06_simulation.R time            (timing of one iteration)
MODE <- if (length(args) >= 1 && !grepl("^[0-9]+$", args[1])) args[1] else "main"
if (length(args) >= 1 && grepl("^[0-9]+$", args[1])) N_ITER <- as.integer(args[1])
if (length(args) >= 2) N_ITER <- as.integer(args[2])
if (length(args) >= 3) N_CORES <- as.integer(args[3])
library(parallel)
if (MODE == "time") {
  set.seed(1); s <- simulate_screen(CAL)
  t1 <- system.time(r <- run_methods(s$ws, do_legacy = FALSE))
  t2 <- system.time(r2 <- run_methods(s$ws, do_legacy = TRUE))
  print(t1); print(t2); print(score_methods(r2, s$truth)[, c("method", "n_called", "sens20", "fdr_strict", "auroc20", "sens_fdr05")])
  quit(save = "no")
}
summarise_sims <- function(sims) sims %>% group_by(across(any_of(c("scenario", "method")))) %>%
  summarise(n_iter = n(), true_hits_ge20 = mean(n_true20), calls = mean(n_called),
            sens_sd = sd(sens20), sensitivity = mean(sens20),
            fdr_strict_sd = sd(fdr_strict), fdr_strict_p10 = quantile(fdr_strict, 0.1),
            fdr_strict_p90 = quantile(fdr_strict, 0.9), fdr_strict = mean(fdr_strict),
            fdr_below20 = mean(fdr20), null_call_rate_pct = 100 * mean(null_call_rate),
            auroc_sd = sd(auroc20, na.rm = TRUE), auroc = mean(auroc20, na.rm = TRUE),
            sens_matched_fdr05 = mean(sens_fdr05), sens_matched_fdr05_sd = sd(sens_fdr05),
            thr_matched_fdr05_median = median(thr_fdr05, na.rm = TRUE),
            sens_matched_fdr10 = mean(sens_fdr10), sens_at_revised_k = mean(sens_at_krev),
            sens_0_20 = mean(s_0_20, na.rm = TRUE), sens_20_40 = mean(s_20_40, na.rm = TRUE),
            sens_40_60 = mean(s_40_60, na.rm = TRUE), sens_60_80 = mean(s_60_80, na.rm = TRUE),
            sens_80_100 = mean(s_80_100, na.rm = TRUE), mock_p05 = mean(mock_p05), .groups = "drop")
cl <- makeCluster(N_CORES)
clusterEvalQ(cl, { source("Continuacion_2026/Revision_PLOSONE/R/functions.R"); NULL })
clusterExport(cl, c("simulate_screen", "run_methods", "score_methods", "CAL", "SC_BASE"))
t0 <- Sys.time()
if (MODE == "main") {
  sims <- parLapply(cl, seq_len(N_ITER), function(it) {
    set.seed(2026 + it)
    s <- simulate_screen(CAL)
    r <- run_methods(s$ws, do_legacy = TRUE)
    sc <- score_methods(r, s$truth); sc$iter <- it; sc$mock_p05 <- attr(r, "mock_p05")
    sc
  })
  stopCluster(cl)
  cat(sprintf("simulation: %d iterations in %.1f min\n", N_ITER, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  sims <- bind_rows(sims)
  saveRDS(sims, file.path(OUT, "data/simulation_results.rds"))
  summ <- summarise_sims(sims) %>% arrange(fdr_strict)
  cat(sprintf("calibration check: simulated mock-compound p<0.05 under revised model = %.1f%% (real data: 8.2%%)\n",
              100 * mean(sims$mock_p05)))
  print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
  write.csv(summ %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "simulation_summary.csv"), row.names = FALSE)
}
if (MODE == "grid") {
  mk <- function(name, ...) { s <- SC_BASE; s$name <- name; a <- list(...); s[names(a)] <- a; s }
  GRID <- list(mk("baseline"),
               mk("hit rate 0.5%", hit_rate = 0.005), mk("hit rate 1.7%", hit_rate = 0.017),
               mk("hit rate 3%", hit_rate = 0.03), mk("hit rate 6%", hit_rate = 0.06),
               mk("offsets x0", off_mult = 0), mk("offsets x0.5", off_mult = 0.5),
               mk("offsets x1.5", off_mult = 1.5), mk("offsets x2", off_mult = 2),
               mk("2 runs per layout", n_runs = 2), mk("4 runs per layout", n_runs = 4),
               mk("6 runs per layout", n_runs = 6),
               mk("non-additive edge effect", edge_amp = 0.3),
               mk("well bias permuted x2", wb_mode = "permuted2x"))
  jobs <- expand.grid(it = seq_len(N_ITER), g = seq_along(GRID))
  clusterExport(cl, c("GRID", "DO_LEGACY_GRID"))
  sims <- parLapply(cl, seq_len(nrow(jobs)), function(j, jobs) {
    it <- jobs$it[j]; g <- jobs$g[j]
    set.seed(50000 + 1000 * g + it)
    s <- simulate_screen(CAL, GRID[[g]])
    r <- run_methods(s$ws, do_legacy = DO_LEGACY_GRID)
    sc <- score_methods(r, s$truth); sc$iter <- it; sc$scenario <- GRID[[g]]$name; sc$mock_p05 <- attr(r, "mock_p05")
    sc
  }, jobs = jobs)
  stopCluster(cl)
  cat(sprintf("grid: %d jobs in %.1f min\n", nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  sims <- bind_rows(sims)
  saveRDS(sims, file.path(OUT, "data/simulation_grid.rds"))
  summ <- summarise_sims(sims)
  write.csv(summ %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "simulation_grid_summary.csv"), row.names = FALSE)
  print(as.data.frame(summ %>% filter(method %in% c("revised", "legacy_both", "bscore_classic", "bscore_mt", "robust_z", "robust_z_mt", "ssmd")) %>%
                        select(scenario, method, sensitivity, fdr_strict, sens_matched_fdr05, auroc, mock_p05) %>%
                        mutate(across(where(is.numeric), ~ round(.x, 3)))))
}
