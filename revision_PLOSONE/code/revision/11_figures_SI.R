## =============================================================================
## 11_figures_SI.R  -  supporting figures S1-S12 (PLOS ONE revision)
## Usage: Rscript 11_figures_SI.R [numbers...]  (default: all)
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
source("Continuacion_2026/Revision_PLOSONE/R/fig_style.R")
suppressMessages(library(ggrepel))
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
W <- commandArgs(trailingOnly = TRUE); if (!length(W)) W <- as.character(1:12)
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col), sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound")) %>% arrange(run_id, well_idx)
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
inv <- read.csv(file.path(TAB, "run_inventory.csv"))

## S1: replicate agreement, raw vs positionally corrected, layouts with a 4th run ---------------
if ("1" %in% W) {
  nb <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))
  raw <- ws %>% group_by(run_id) %>% mutate(v = auc60 / median(auc60[!is_control])) %>% ungroup() %>%
    select(run_id, layout, well_idx, is_control, v)
  cor_df <- nb %>% select(run_id, layout, well_idx, is_control, y) %>% left_join(raw, by = c("run_id", "layout", "well_idx", "is_control"))
  agree <- bind_rows(lapply(c(1, 5, 18), function(L) {
    d <- cor_df %>% filter(layout == L, !is_control); runs <- sort(unique(d$run_id))
    bind_rows(lapply(runs, function(r) {
      o <- d %>% filter(run_id != r) %>% group_by(well_idx) %>% summarise(vo = median(v), yo = median(y), .groups = "drop")
      x <- d %>% filter(run_id == r) %>% left_join(o, by = "well_idx")
      bind_rows(data.frame(layout = L, run = r, scale = "Before positional correction", a = x$v, b = x$vo),
                data.frame(layout = L, run = r, scale = "After revised correction", a = x$y, b = x$yo))
    }))
  }))
  agree$used <- inv$used_original[match(agree$run, inv$run_id)]
  agree$run_lab <- paste0(sub("_r", " r", agree$run), ifelse(agree$used, "", "*"))
  agree$scale <- factor(agree$scale, levels = c("Before positional correction", "After revised correction"))
  rr <- agree %>% group_by(scale, run_lab) %>% summarise(rho = cor(a, b, method = "spearman"), .groups = "drop")
  p <- ggplot(agree, aes(b, a)) + geom_abline(linetype = "dashed", colour = REFL) +
    geom_point(aes(colour = used), size = 0.6) +
    geom_text(data = rr, aes(x = 0.03, y = 1.47, label = sprintf("\u03c1 = %.2f", rho)), hjust = 0, vjust = 1, size = 2.3) +
    facet_grid(scale ~ run_lab) + coord_cartesian(xlim = c(0, 1.5), ylim = c(0, 1.5)) +
    scale_x_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "", "1", "")) +
    scale_colour_manual(values = c(`TRUE` = OK[["blue"]], `FALSE` = HIT), labels = c("Not used in first analysis", "Used"), name = NULL) +
    labs(x = "Median of the other plate-runs of the layout", y = "Plate-run value") + theme_plos(8) + theme(legend.position = "top")
  save_plos(p, "S1_Fig", width = 7.5, height = 4.4)
}

## S2: positional heat maps -------------------------------------------------------------------
if ("2" %in% W) {
  nf <- normalize_runs(ws, "bscore12_nofloor")
  a <- ws %>% group_by(run_id) %>% mutate(v = auc60 / median(auc60[!is_control])) %>% ungroup() %>%
    group_by(row, col) %>% summarise(v = median(v), .groups = "drop") %>% mutate(panel = "A  AUC / plate median (before correction)")
  b <- nf %>% group_by(row, col) %>% summarise(v = median(y), .groups = "drop") %>% mutate(panel = "B  After full-plate median polish")
  nb <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))
  cc <- nb %>% group_by(row, col) %>% summarise(v = 1 + median(wbias), .groups = "drop") %>% mutate(panel = "C  Well-position correction term (1 + bias)")
  d <- bind_rows(a, b, cc)
  p <- ggplot(d, aes(factor(col), factor(row, levels = rev(LETTERS[1:8])), fill = v)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", v)), size = 2.2) + facet_wrap(~panel, ncol = 1) +
    scale_fill_gradient2(low = HIT, mid = "white", high = OK[["blue"]], midpoint = 1, limits = c(0.85, 1.15), oob = scales::squish,
                         name = "Median over\n60 plate-runs") +
    labs(x = "Column", y = "Row") + theme_plos(8) + theme(panel.grid = element_blank())
  save_plos(p, "S2_Fig", width = 6.5, height = 7.5)
}

## S3: ICC with bootstrap CI ------------------------------------------------------------------------
lab_norm <- c(raw = "Raw AUC", ctrl_median = "Control median", medoid = "Single control well",
              bscore10_ctrl = "First analysis: B-score (8x10) + control median", rz_ctrl = "Control robust z",
              plate_median = "Plate median", rz_plate = "Plate robust z", bscore_classic = "Classical B-score",
              bscore12_plate = "Full-plate median polish", bscore12_wc = "Revised: full plate + well correction")
if ("3" %in% W) {
  bm <- read.csv(file.path(TAB, "normalization_benchmark_partA.csv")) %>% mutate(lab = factor(lab_norm[method], levels = rev(lab_norm)))
  p <- ggplot(bm, aes(icc, lab, colour = method == "bscore12_wc")) + geom_errorbarh(aes(xmin = icc_lo, xmax = icc_hi), height = 0) +
    geom_point(size = 2) + scale_colour_manual(values = c(`TRUE` = REV, `FALSE` = "black"), guide = "none") +
    labs(x = "Inter-replicate ICC(A,1) with 95% bootstrap CI", y = NULL) + theme_plos()
  save_plos(p, "S3_Fig", width = 6, height = 3.2)
}

## S4: per-run QC -------------------------------------------------------------------------------------------
if ("4" %in% W) {
  qc <- read.csv(file.path(TAB, "S_run_QC.csv")) %>% mutate(run_id = factor(run_id, levels = run_id[order(layout, rep_num)]))
  q <- qc %>% select(run_id, used_original, ctrl_cv_pct, cmpd_to_ctrl, ctrl_sd_corrected) %>%
    pivot_longer(c(ctrl_cv_pct, cmpd_to_ctrl, ctrl_sd_corrected)) %>%
    mutate(name = factor(name, levels = c("ctrl_cv_pct", "cmpd_to_ctrl", "ctrl_sd_corrected"),
                         labels = c("Control CV of raw AUC (%)", "Median compound / median control AUC",
                                    "SD of corrected control AUC_rel")))
  ref <- data.frame(name = levels(q$name), y = c(20, 1, 0.15))
  p <- ggplot(q, aes(run_id, value, fill = used_original)) + geom_col(width = 0.75) +
    geom_hline(data = ref, aes(yintercept = y), linetype = "dashed", colour = REFL) +
    facet_wrap(~name, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c(`TRUE` = OK[["blue"]], `FALSE` = HIT), labels = c("Not used in first analysis", "Used"), name = NULL) +
    labs(x = NULL, y = NULL) + theme_plos(8) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6.5),
                                                     legend.position = "top")
  save_plos(p, "S4_Fig", width = 7.5, height = 6)
}

## S5: simulation calibration and AUROC ---------------------------------------------------------------
if ("5" %in% W) {
  sims <- readRDS(file.path(OUT, "data/simulation_results.rds"))
  cal <- sims %>% distinct(iter, mock_p05)
  pA <- ggplot(cal, aes(100 * mock_p05)) + geom_histogram(bins = 30, fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_vline(xintercept = 8.2, colour = HIT, linewidth = 0.8) + geom_vline(xintercept = 5, linetype = "dashed", colour = REFL) +
    labs(x = "Simulated DMSO mock compounds with P < 0.05 (%)", y = "Simulated screens") + theme_plos()
  keep <- names(METHOD_SHORT)
  s <- sims %>% filter(method %in% keep) %>% mutate(m = factor(METHOD_SHORT[method], levels = rev(METHOD_SHORT)))
  pB <- ggplot(s, aes(auroc20, m)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    labs(x = "AUROC (true inhibition >= 20%)", y = NULL) + theme_plos()
  pC <- ggplot(s, aes(n_called, m)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    geom_vline(xintercept = mean(sims$n_true20), linetype = "dashed", colour = REFL) +
    scale_x_continuous(trans = "log1p", breaks = c(0, 5, 10, 20, 50, 100, 200)) +
    labs(x = "Calls per simulated screen", y = NULL) + theme_plos()
  p <- grid_plos(pA, grid_plos(pB, pC, nrow = 1, labels = c("B", "C")), ncol = 1, labels = c("A", ""), rel_heights = c(0.8, 1.2))
  save_plos(p, "S5_Fig", width = 7.5, height = 5.5)
}

## S6: spike-in, all methods ---------------------------------------------------------------------------------
if ("6" %in% W) {
  sp <- readRDS(file.path(OUT, "data/spikein_results.rds"))
  keep <- c("revised", "revised_noWC", "legacy_both", "legacy_lmm", "robust_z", "bscore_classic", "ssmd", "preliminary")
  b <- sp %>% filter(stat == "auc60", method %in% keep) %>%
    mutate(bin = cut(I60, c(-Inf, seq(0.1, 0.9, 0.1), Inf), labels = FALSE)) %>%
    group_by(type, method, bin) %>% summarise(I = mean(I60), sens = mean(called, na.rm = TRUE), n = n(), .groups = "drop") %>% filter(n >= 10)
  b$type <- factor(b$type, levels = c("amplitude", "lag", "rate"), labels = c("Amplitude (yield)", "Lag extension", "Rate reduction"))
  cols <- c(revised = REV, revised_noWC = OK[["skyblue"]], legacy_both = HIT, legacy_lmm = "#8F5577", robust_z = OK[["blue"]],
            bscore_classic = "grey55", ssmd = "grey35", preliminary = "black")
  pA <- ggplot(b, aes(100 * I, sens, colour = method)) + geom_line(linewidth = 0.5) + geom_point(size = 0.9) + facet_wrap(~type) +
    scale_colour_manual(values = cols, labels = METHOD_SHORT, name = NULL) +
    labs(x = "Realized reduction of AUC 0-60 h (%)", y = "Sensitivity") + theme_plos(8) + theme(legend.position = "top")
  bg <- sp %>% filter(stat == "auc60", method %in% keep) %>% group_by(method, type, iter) %>% summarise(bg = n_bg_called[1], .groups = "drop") %>%
    mutate(m = factor(METHOD_SHORT[method], levels = rev(METHOD_SHORT)))
  pB <- ggplot(bg, aes(bg, m)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    scale_x_continuous(trans = "log1p", breaks = c(0, 1, 5, 10, 50, 100, 200)) +
    labs(x = "Calls among un-spiked background compounds per iteration", y = NULL) + theme_plos(8)
  p <- grid_plos(pA, pB, ncol = 1, rel_heights = c(1.2, 0.9))
  save_plos(p, "S6_Fig", width = 7.5, height = 6)
}

## S7: summary statistics on the real data ------------------------------------------------------------------
if ("7" %in% W) {
  se <- read.csv(file.path(TAB, "statistics_vs_reference.csv"))
  se$statistic <- gsub("dOD600", "ΔOD600", se$statistic)
  se$statistic <- factor(se$statistic, levels = rev(se$statistic))
  pA <- ggplot(se, aes(auroc_ref, statistic)) + geom_col(fill = "grey70", colour = "grey30", width = 0.7) +
    geom_text(aes(label = sprintf("%.2f", auroc_ref)), hjust = -0.15, size = 2.7) + coord_cartesian(xlim = c(0.5, 0.85)) +
    labs(x = "AUROC vs reference set", y = NULL) + theme_plos()
  pB <- ggplot(se, aes(mock_p05_pct, statistic)) + geom_col(fill = "grey70", colour = "grey30", width = 0.7) +
    geom_vline(xintercept = 5, linetype = "dashed", colour = REFL) +
    labs(x = "DMSO mock compounds with P < 0.05 (%)", y = NULL) + theme_plos() + theme(axis.text.y = element_blank())
  base <- readRDS(file.path(OUT, "data/well_stats_all.rds"))
  pC <- ggplot(base, aes(rsq_like)) + geom_histogram(bins = 60, fill = "grey70", colour = "grey30", linewidth = 0.2) +
    scale_x_continuous(limits = c(0.5, 1)) + labs(x = "Pseudo-R2 of the logistic fit (0-60 h)", y = "Wells") + theme_plos()
  p <- grid_plos(grid_plos(pA, pB, nrow = 1, rel_widths = c(1.4, 1), labels = c("A", "B")), pC, ncol = 1, labels = c("", "C"))
  save_plos(p, "S7_Fig", width = 7.5, height = 5.2)
}

## S8: a priori reference compounds ---------------------------------------------------------------------------------
if ("8" %in% W) {
  refs <- readRDS(file.path(OUT, "data/reference_sets.rds"))
  d <- prim %>% filter(unit_type == "compound") %>%
    mutate(set = case_when(compound %in% refs$R1 ~ "R1 antifungal agents", compound %in% refs$R2 ~ "R2 antiseptics",
                           TRUE ~ "Rest of library"))
  d$set <- factor(d$set, levels = c("Rest of library", "R1 antifungal agents", "R2 antiseptics"))
  p <- ggplot(d, aes(mean_rel, set)) +
    geom_vline(xintercept = c(0.8, 1), linetype = c("dashed", "dotted"), colour = REFL) +
    geom_jitter(data = d %>% filter(set == "Rest of library"), height = 0.25, size = 0.4, colour = "grey70") +
    geom_point(data = d %>% filter(set != "Rest of library"), aes(colour = call), size = 1.6) +
    geom_text_repel(data = d %>% filter(set != "Rest of library"), aes(label = short_name(compound)), size = 2.4,
                    max.overlaps = 60, segment.size = 0.15, min.segment.length = 0, seed = 2, direction = "both") +
    scale_colour_manual(values = c(`TRUE` = HIT, `FALSE` = "black"), labels = c("Not called", "Called"), name = NULL) +
    labs(x = expression("Mean AUC"[rel]), y = NULL) + theme_plos(8) + theme(legend.position = "top")
  save_plos(p, "S8_Fig", width = 7.5, height = 5.5)
}

## S9: Bayesian full-library model ---------------------------------------------------------------------------------
if ("9" %in% W) {
  bt <- read.csv(file.path(TAB, "bayes_full_units.csv"))
  bt$grp <- ifelse(bt$unit_type == "mock", "DMSO mock compound", ifelse(bt$call, "Frequentist hit", "Compound"))
  pA <- ggplot(bt %>% arrange(grp == "Frequentist hit"), aes(mean_rel - 1, post_mean, colour = grp)) +
    geom_abline(linetype = "dashed", colour = REFL) + geom_point(size = 0.8) +
    scale_colour_manual(values = c(Compound = "grey65", `DMSO mock compound` = "black", `Frequentist hit` = HIT), name = NULL) +
    labs(x = expression("Mean AUC"[rel] - 1), y = "Posterior mean unit effect") + theme_plos() + theme(legend.position = "top")
  pB <- ggplot(bt %>% filter(unit_type == "compound") %>% arrange(call), aes(-log10(pmax(fdr, 1e-8)), p_inhib20, colour = call)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", colour = REFL) + geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = REFL) +
    geom_point(size = 0.9) + scale_colour_manual(values = c(`TRUE` = HIT, `FALSE` = "grey65"), labels = c("Not called", "Frequentist hit"), name = NULL) +
    labs(x = expression(-log[10] ~ "(BH-FDR, frequentist)"), y = "P(inhibition >= 20% | data)") + theme_plos() + theme(legend.position = "top")
  p <- grid_plos(pA, pB, nrow = 1)
  save_plos(p, "S9_Fig", width = 7.5, height = 3.6)
}

## S10: fPCA -------------------------------------------------------------------------------------------------------
if ("10" %in% W) {
  fp <- readRDS(file.path(OUT, "data/fpca_revised.rds"))
  pa <- 100 * fp$pve_a; ps <- 100 * fp$pve_s
  sa <- sprintf("A  Amplitude included (fPC1 %.1f%%, fPC2 %.1f%%)", pa[1], pa[2])
  sb <- sprintf("B  Shape only (fPC1 %.1f%%, fPC2 %.1f%%, fPC3 %.1f%%)", ps[1], ps[2], ps[3])
  ef <- bind_rows(
    data.frame(t = fp$grid, v = fp$fp_a$efunctions[, 1], comp = "fPC1", set = sa),
    data.frame(t = fp$grid, v = fp$fp_a$efunctions[, 2], comp = "fPC2", set = sa),
    data.frame(t = fp$grid, v = fp$fp_s$efunctions[, 1], comp = "fPC1", set = sb),
    data.frame(t = fp$grid, v = fp$fp_s$efunctions[, 2], comp = "fPC2", set = sb),
    data.frame(t = fp$grid, v = fp$fp_s$efunctions[, 3], comp = "fPC3", set = sb))
  pA <- ggplot(ef, aes(t, v, colour = comp)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.7) +
    facet_wrap(~set, nrow = 1) + scale_colour_manual(values = c(fPC1 = OK[["blue"]], fPC2 = REV, fPC3 = HIT), name = NULL) +
    labs(x = "Time (h)", y = "Eigenfunction") + theme_plos() + theme(legend.position = "top")
  sc <- fp$sc %>% left_join(prim %>% select(unit, call, compound), by = "unit") %>%
    mutate(grp = ifelse(unit_type == "mock", "DMSO mock compound", ifelse(call %in% TRUE, "AUC hit", "Compound")))
  out <- sc %>% filter(unit_type == "compound", abs(s1) > fp$env[1] | abs(s2) > fp$env[2])
  pB <- ggplot(sc %>% arrange(grp == "AUC hit"), aes(s1, s2, colour = grp)) +
    annotate("rect", xmin = -fp$env[1], xmax = fp$env[1], ymin = -fp$env[2], ymax = fp$env[2], fill = NA, colour = REFL, linetype = "dashed") +
    geom_point(size = 0.7) + geom_text_repel(data = out, aes(label = short_name(compound)), colour = "black", size = 2.6, seed = 1) +
    scale_colour_manual(values = c(Compound = "grey70", `DMSO mock compound` = "black", `AUC hit` = HIT), name = NULL) +
    labs(x = "Shape fPC1 score (unit mean)", y = "Shape fPC2 score (unit mean)") + theme_plos() + theme(legend.position = "right")
  p <- grid_plos(pA, pB, ncol = 1, labels = c("", "C"))
  save_plos(p, "S10_Fig", width = 7.5, height = 6)
}

## S11: optical interference --------------------------------------------------------------------------------------
if ("11" %in% W) {
  cmp <- read.csv(file.path(TAB, "primary_compound_results.csv"))
  d <- cmp %>% arrange(od0_excess) %>% mutate(rank = row_number())
  pA <- ggplot(d, aes(rank, od0_excess, colour = optical_flag)) + geom_point(size = 0.6) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = REFL) +
    geom_text_repel(data = d %>% filter(optical_flag), aes(label = short_name(compound)), colour = "black", size = 2.6, seed = 1,
                    nudge_x = -300, direction = "y") +
    scale_colour_manual(values = c(`TRUE` = HIT, `FALSE` = "grey60"), guide = "none") +
    labs(x = "Compound units ranked by t = 0 excess", y = "t = 0 OD600 minus control median") + theme_plos()
  dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5")
  csb <- ws %>% filter(compound == "Chicago sky blue 6B") %>% select(run_id, well_idx, layout)
  cur <- dat %>% semi_join(csb, by = c("run_id", "well_idx")) %>% mutate(what = paste0("Chicago sky blue 6B, layout ", layout))
  med <- dat %>% filter(layout %in% c(6, 19), !is_control) %>% group_by(layout, run_id, time_h) %>% summarise(od = median(od), .groups = "drop") %>%
    mutate(what = paste0("Plate median, layout ", layout))
  pB <- ggplot(bind_rows(cur, med), aes(time_h, od, group = paste(run_id, what), colour = what, linetype = grepl("median", what))) +
    geom_line(linewidth = 0.5) + scale_colour_manual(values = c(HIT, OK[["blue"]], "grey40", "grey70"), name = NULL) +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
    labs(x = "Time (h)", y = "Raw OD600") + theme_plos() + theme(legend.position = "right")
  p <- grid_plos(pA, pB, ncol = 1)
  save_plos(p, "S11_Fig", width = 7.5, height = 5.5)
}

## S12: sensitivity analyses ------------------------------------------------------------------------------------------
if ("12" %in% W) {
  sens <- readRDS(file.path(OUT, "data/sensitivity_results.rds"))
  leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
  core18 <- setdiff(leg$unit[leg$call_legacy], c("Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid"))
  allh <- unique(unlist(lapply(sens, function(r) r$unit[r$unit_type == "compound" & r$call])))
  lab <- c(primary = "Primary (60 runs)", submitted_51 = "51 runs of first analysis", submitted_57 = "57 runs selected in 2024",
           qc_ctrlSD015 = "Excluding 3 QC-flagged runs", no_wellcorr = "No well correction", auc100 = "AUC 0-100 h",
           ctrl_median = "Control-median normalization", bscore10_ctrl = "Normalization of first analysis", plate_median = "Plate median, no positional")
  t <- bind_rows(lapply(names(sens), function(n) {
    r <- sens[[n]] %>% filter(unit %in% allh)
    data.frame(analysis = lab[n], unit = r$unit, compound = r$compound, status = ifelse(r$call, "Called", ifelse(r$fdr < 0.05, "FDR < 0.05, effect < 20%", "Not called")))
  }))
  t <- bind_rows(t, data.frame(analysis = "First-analysis hits (18)", unit = unique(t$unit), compound = t$compound[match(unique(t$unit), t$unit)]) %>%
                   mutate(status = ifelse(compound %in% core18, "Called", "Not called")))
  ordu <- prim %>% filter(unit %in% allh) %>% arrange(mean_rel)
  full <- expand.grid(analysis = unique(t$analysis), unit = unique(t$unit), stringsAsFactors = FALSE)
  t <- full %>% left_join(t, by = c("analysis", "unit")) %>%
    mutate(compound = prim$compound[match(unit, prim$unit)], status = ifelse(is.na(status), "Not analysed (layout excluded)", status))
  t$cl <- factor(paste0(short_name(t$compound), " (L", sub("^L(\\d+)_.*", "\\1", t$unit), ")"),
                 levels = rev(paste0(short_name(ordu$compound), " (L", sub("^L(\\d+)_.*", "\\1", ordu$unit), ")")))
  t$analysis <- factor(t$analysis, levels = c(lab, "First-analysis hits (18)"))
  p <- ggplot(t, aes(analysis, cl, fill = status)) + geom_tile(colour = "white") +
    scale_fill_manual(values = c(Called = HIT, `FDR < 0.05, effect < 20%` = OK[["skyblue"]], `Not called` = "grey92", `Not analysed (layout excluded)` = "white"), name = NULL) +
    labs(x = NULL, y = NULL) + theme_plos(8) + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
  save_plos(p, "S12_Fig", width = 7.5, height = 7.5)
}
