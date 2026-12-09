## =============================================================================
## functions.R  -  shared helpers for the PLOS ONE revision analyses
## =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(limma); library(lme4); library(lmerTest)})

## ---- plate matrix helpers -------------------------------------------------------
## x: numeric vector of 96 well values in reading order (A1..A12, B1..H12)
as_plate <- function(x) matrix(x, nrow = 8, ncol = 12, byrow = TRUE)
from_plate <- function(m) as.vector(t(m))

## ---- normalizations (all return AUC_rel on a scale where 1 = neutral) ------------
## (i) control-median (submitted P2.1)
norm_ctrl_median <- function(auc, is_ctrl) auc / median(auc[is_ctrl])

## (ii) submitted pipeline: additive median polish on the 8x10 compound block
##      (controls not corrected), corrected = overall + residual, / control median
norm_bscore10_ctrl <- function(auc, is_ctrl) {
  m <- as_plate(auc); blk <- m[, 2:11]
  mp <- medpolish(blk, trace.iter = FALSE, na.rm = TRUE)
  m[, 2:11] <- mp$overall + mp$residuals
  from_plate(m) / median(auc[is_ctrl])
}

## (iii) revised pipeline: additive median polish on the FULL 8x12 plate
##       (control columns included, so the edge-column effects are estimated and
##       removed), scaled by the plate overall effect (sample-based reference);
##       values floored at 0 (= no growth).
norm_bscore12_plate <- function(auc, floor0 = TRUE) {
  mp <- medpolish(as_plate(auc), trace.iter = FALSE, na.rm = TRUE)
  rel <- from_plate(1 + mp$residuals / mp$overall)
  if (floor0) rel <- pmax(rel, 0)
  rel
}

## (iv) plate (sample) median without positional correction
norm_plate_median <- function(auc, is_ctrl) auc / median(auc[!is_ctrl])

## (v) classical B-score of Brideau et al. 2003: residual / MAD(residuals),
##     median polish on the compound block; returned as a score (0 = neutral)
bscore_classic <- function(auc) {
  m <- as_plate(auc); mp <- medpolish(m[, 2:11], trace.iter = FALSE, na.rm = TRUE)
  r <- mp$residuals / mad(mp$residuals, na.rm = TRUE)
  out <- rep(NA_real_, 96); mm <- matrix(NA_real_, 8, 12); mm[, 2:11] <- r
  from_plate(mm)
}

## (vi) robust z-score vs plate compound wells (sample-based, cellHTS2-like)
robust_z_plate <- function(auc, is_ctrl) {
  (auc - median(auc[!is_ctrl])) / mad(auc[!is_ctrl])
}

## (vii) robust z-score vs controls (control-based)
robust_z_ctrl <- function(auc, is_ctrl) (auc - median(auc[is_ctrl])) / mad(auc[is_ctrl])

## (v-b) relative effect on the scale of the classical B-score decomposition:
##       1 + residual / overall of the 8 x 10 library-block median polish (controls NA).
##       Used for the effect-size floor when the classical B-score is followed by the
##       moderated test (revision R2, "B-score + moderated t + 20% floor").
bscore10_rel <- function(auc) {
  m <- as_plate(auc); mp <- medpolish(m[, 2:11], trace.iter = FALSE, na.rm = TRUE)
  mm <- matrix(NA_real_, 8, 12); mm[, 2:11] <- 1 + mp$residuals / mp$overall
  from_plate(mm)
}

## (iii-b) leave-one-out version of (iii): the row, column and overall effects used to
##         correct a well are estimated with that well removed, so that no well (control
##         or compound) contributes to its own row or column effect (revision R2).
norm_bscore12_loo <- function(auc) {
  m <- as_plate(auc); out <- numeric(96)
  for (k in 1:96) {
    i <- ceiling(k / 12); j <- (k - 1) %% 12 + 1
    mk <- m; mk[i, j] <- NA
    mp <- medpolish(mk, trace.iter = FALSE, na.rm = TRUE)
    out[k] <- 1 + (m[i, j] - mp$overall - mp$row[i] - mp$col[j]) / mp$overall
  }
  out
}

## (viii) single reference well: control medoid (proxy of the DTW-centroid baseline)
norm_medoid <- function(auc, is_ctrl) {
  c <- auc[is_ctrl]; md <- c[which.min(sapply(c, function(v) sum(abs(c - v))))]
  auc / md
}

## ---- apply a normalization per run ------------------------------------------------
## ws: well table with run_id, well_idx (1..96), is_control, value column `val`
normalize_runs <- function(ws, method, val = "auc60") {
  ws <- ws %>% arrange(run_id, well_idx)
  out <- ws %>% group_by(run_id) %>% group_modify(function(d, k) {
    stopifnot(nrow(d) == 96)
    a <- d[[val]]; ic <- d$is_control
    d$y <- switch(method,
      ctrl_median    = norm_ctrl_median(a, ic),
      bscore10_ctrl  = norm_bscore10_ctrl(a, ic),
      bscore12_plate = norm_bscore12_plate(a),
      bscore12_nofloor = norm_bscore12_plate(a, floor0 = FALSE),
      bscore12_wc    = norm_bscore12_plate(a, floor0 = FALSE),   # well correction applied below
      plate_median   = norm_plate_median(a, ic),
      bscore_classic = bscore_classic(a),
      bscore10_rel   = bscore10_rel(a),
      bscore12_loo_wc = norm_bscore12_loo(a),                  # well correction applied below
      rz_plate       = robust_z_plate(a, ic),
      rz_ctrl        = robust_z_ctrl(a, ic),
      medoid         = norm_medoid(a, ic),
      raw            = a,
      stop("unknown method"))
    d
  }) %>% ungroup()
  if (method %in% c("bscore12_wc", "bscore12_loo_wc")) out <- well_correct(out)
  out
}

## ---- across-run well-position correction (leave-layout-out) -------------------------------
## After within-run median polish, a residual bias specific to each physical well position
## (e.g. corner wells) can remain. Following the "well correction" idea of Makarenkov et
## al. (2007), it is estimated for every well position as the median of (AUC_rel - 1) at
## that position over all plate-runs of the OTHER layouts (so a compound never contributes
## to its own correction) and subtracted. Input: unfloored AUC_rel in column y.
well_correct <- function(nb, floor0 = TRUE) {
  nb$wbias <- NA_real_
  for (w in unique(nb$well_idx)) {
    iw <- which(nb$well_idx == w)
    for (L in unique(nb$layout[iw])) {
      tgt <- iw[nb$layout[iw] == L]
      nb$wbias[tgt] <- median(nb$y[iw[nb$layout[iw] != L]] - 1, na.rm = TRUE)
    }
  }
  nb$y <- nb$y - nb$wbias
  if (floor0) nb$y <- pmax(nb$y, 0)
  nb
}

## ---- revised inference: replicate-level moderated t (limma) ---------------------------
## d: compound-well table with columns unit (compound id), run_id, y (AUC_rel, 1 = neutral)
## returns one row per unit: mean effect, moderated t, p, BH-FDR
limma_units <- function(d, null_value = 1) {
  d <- d %>% mutate(z = y - null_value)
  w <- d %>% select(unit, rep_slot, z) %>%
    pivot_wider(names_from = rep_slot, values_from = z)
  M <- as.matrix(w[, -1]); rownames(M) <- w$unit
  fit <- lmFit(M, design = matrix(1, ncol(M), 1))
  fit <- eBayes(fit, robust = TRUE)
  tt <- topTable(fit, coef = 1, number = Inf, sort.by = "none")
  data.frame(unit = rownames(M), n_rep = rowSums(!is.na(M)),
             effect = tt$logFC, mean_rel = tt$logFC + null_value,
             t = tt$t, p = tt$P.Value, fdr = p.adjust(tt$P.Value, "BH"),
             s2_post = fit$s2.post, df_total = fit$df.total, stringsAsFactors = FALSE)
}

## ---- submitted (legacy) inference, reproduced exactly ---------------------------------
## ANOVA: compound replicate AUCs (B-scored, cols 2-11) vs the controls of ALL runs of
##        the same layout pooled; BH across compounds.
## LMM  : per compound, auc ~ Chemical + (1|layout) on the compound wells plus ALL
##        control wells of the library; BH across compounds.
## Call : FDR < 0.05 in both.
legacy_inference <- function(cw, cc, fast_lmm = TRUE) {
  ## cw: compound wells with unit, layout, auc_b (B-scored AUC); cc: controls with layout, auc
  units <- unique(cw$unit)
  ## (R2) the signed differences compound - control are also returned, so that the legacy
  ## tests can be ranked for inhibition; the p-values are unchanged
  an <- sapply(units, function(u) {
    a <- cw$auc_b[cw$unit == u]; L <- cw$layout[cw$unit == u][1]
    b <- cc$auc[cc$layout == L]
    g <- factor(c(rep("c", length(a)), rep("k", length(b))))
    c(p = anova(lm(c(a, b) ~ g))$`Pr(>F)`[1], d = mean(a) - mean(b))
  })
  cc$layout_f <- factor(cc$layout)
  lm_ <- sapply(units, function(u) {
    a <- cw[cw$unit == u, ]
    dd <- data.frame(auc = c(a$auc_b, cc$auc),
                     g = factor(c(rep("k", nrow(a)), rep("c", nrow(cc))), levels = c("c", "k")),
                     layout_f = factor(c(a$layout, cc$layout)))
    fit <- suppressMessages(suppressWarnings(
      lmerTest::lmer(auc ~ g + (1 | layout_f), data = dd, REML = FALSE)))
    cf <- coef(summary(fit)); c(p = cf[2, "Pr(>|t|)"], d = cf[2, "Estimate"])
  })
  data.frame(unit = units, p_anova = an["p", ], fdr_anova = p.adjust(an["p", ], "BH"),
             p_lmm = lm_["p", ], fdr_lmm = p.adjust(lm_["p", ], "BH"),
             d_anova = an["d", ], d_lmm = lm_["d", ], stringsAsFactors = FALSE) %>%
    mutate(call_legacy = fdr_anova < 0.05 & fdr_lmm < 0.05)
}

## ---- (R2) oracle matched-FDR operating point --------------------------------------------
## score: larger = stronger evidence of inhibition; is_null: no planted effect; is_pos: true
## inhibition >= 20%. Returns the sensitivity at the largest top-k list whose false
## discovery proportion is <= q, the list size and the score at the cut-off.
oracle_fdr <- function(score, is_null, is_pos, q) {
  ok <- is.finite(score); score <- score[ok]; is_null <- is_null[ok]; is_pos <- is_pos[ok]
  o <- order(score, decreasing = TRUE); k <- seq_along(o)
  fdp <- cumsum(is_null[o]) / k
  K <- suppressWarnings(max(which(fdp <= q)))
  if (!is.finite(K)) return(c(sens = 0, k = 0, thr = NA_real_))
  c(sens = sum(is_pos[o][seq_len(K)]) / max(1, sum(is_pos)), k = K, thr = score[o][K])
}

## ---- per-well growth statistics -------------------------------------------------------------
## t: hours; od: raw OD600 (blank not subtracted). g = max(od - od[1], 0).
trap <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
well_stats <- function(t, od, fit_logistic = TRUE) {
  g <- pmax(od - od[1], 0)
  i60 <- t <= 60.5
  out <- c(auc60 = trap(t[i60], g[i60]), auc100 = trap(t, g), od60 = g[max(which(i60))], od100 = g[length(g)])
  ## kinetic parameters on the smoothed 0-60 h trajectory (as in the submitted P2.4):
  ## mu_max = maximum absolute growth rate (OD h^-1); lag = tangent at mu_max meets 0
  tt <- t[i60]; gg <- g[i60]
  gs <- if (sd(gg) > 0) predict(smooth.spline(tt, gg, df = 10), tt)$y else gg
  d <- c(NA, diff(gs, lag = 2) / diff(tt, lag = 2), NA); d[!is.finite(d)] <- 0; d <- pmax(d, 0, na.rm = TRUE)
  d[is.na(d)] <- 0
  mu <- max(d); im <- which.max(d)
  lag <- if (mu > 0) max(0, min(tt[im] - gs[im] / mu, tt[im])) else NA_real_
  thr <- which(g >= 0.1)
  out <- c(out, mu_max = mu, lag = lag, t_thr = if (length(thr)) t[thr[1]] else max(t))
  if (fit_logistic) {
    f <- tryCatch(growthcurver::SummarizeGrowth(tt, od[i60]), error = function(e) NULL)
    ok <- !is.null(f) && f$vals$note == ""
    out <- c(out, k = if (ok) f$vals$k else NA_real_, r = if (ok) f$vals$r else NA_real_,
             auc_l = if (ok) f$vals$auc_l else NA_real_, sigma = if (ok) f$vals$sigma else NA_real_,
             rsq_like = if (ok) 1 - f$vals$sigma^2 / var(od[i60]) else NA_real_)
  }
  out
}

## ---- ICC(A,1) with bootstrap CI ------------------------------------------------------
icc_a1 <- function(M) {
  M <- M[complete.cases(M), , drop = FALSE]
  irr::icc(M, model = "twoway", type = "agreement", unit = "single")$value
}
icc_boot <- function(M, B = 1000, seed = 2026) {
  set.seed(seed); M <- M[complete.cases(M), , drop = FALSE]
  est <- icc_a1(M)
  bs <- replicate(B, icc_a1(M[sample(nrow(M), replace = TRUE), , drop = FALSE]))
  c(icc = est, lo = unname(quantile(bs, 0.025)), hi = unname(quantile(bs, 0.975)))
}
