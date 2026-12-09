## =============================================================================
## 18_figures_R2.R  -  supporting figures added in the second revision (PONE-D-26-39244R1)
##   S11_Fig  (article S12 Fig)  optical and curve-shape artefacts (replaces the R1 version)
##   S13_Fig  real-data null without self-correction and a threshold chosen on held-out mock compounds
##   S14_Fig  simulation scenarios (written by 06_simulation.R grid -> drawn here)
##   S15_Fig  AUC over 0-60 h and over 0-100 h side by side
##   S16_Fig  fixed well positions: duplicated compounds, same-drug pairs and the positional stress test
##   S17_Fig  external potency data (ChEMBL, S. cerevisiae) against the screen results
## Supporting figures 1-12 keep the numbering of the first revision; this script writes the files with
## the internal number S11 for the artefact figure (article S12 Fig) and S13-S17 for the new ones.
## Usage: Rscript 18_figures_R2.R [11 13 14 15 16 17]   (default: all)
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
source("Continuacion_2026/Revision_PLOSONE/R/fig_style.R")
suppressMessages(library(ggrepel))
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
W <- commandArgs(trailingOnly = TRUE); if (!length(W)) W <- c("11", "13", "14", "15", "16", "17")
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
R2 <- readRDS(file.path(OUT, "data/r2_robustness.rds"))
cmp <- prim %>% filter(unit_type == "compound"); mck <- prim %>% filter(unit_type == "mock")

## S11 (article S12 Fig): optical and curve-shape artefacts --------------------------------------------
if ("11" %in% W) {
  fl <- R2$flags
  d <- fl %>% filter(unit_type == "compound") %>% arrange(od0_excess) %>% mutate(rank = row_number())
  pA <- ggplot(d, aes(rank, od0_excess, colour = optical_flag)) + geom_point(size = 0.6) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = REFL) +
    geom_text_repel(data = d %>% filter(optical_flag), aes(label = short_name(compound)), colour = "black", size = 2.4,
                    seed = 1, nudge_x = -350, direction = "y", segment.size = 0.2) +
    scale_colour_manual(values = c(`TRUE` = HIT, `FALSE` = "grey60"), guide = "none") +
    labs(x = "Library units ranked by t = 0 excess", y = "t = 0 OD600 minus control median") + theme_plos(8)
  thr <- R2$THR
  e <- fl %>% mutate(grp = case_when(call ~ "Hit", unit_type == "mock" ~ "DMSO mock compound", TRUE ~ "Library unit"),
                     decline = ifelse(is.na(decline_max), 0, decline_max))
  lab_e <- e %>% filter(call, any_flag)
  pB <- ggplot(e %>% arrange(grp == "Hit"), aes(early_excess_max, decline, colour = grp, shape = grp)) +
    geom_vline(xintercept = thr[["early_excess"]], linetype = "dashed", colour = REFL) +
    geom_hline(yintercept = thr[["post_peak_decline"]], linetype = "dashed", colour = REFL) +
    geom_point(size = 0.8) +
    geom_text_repel(data = lab_e, aes(label = short_name(compound)), colour = "black", size = 2.4, seed = 2, segment.size = 0.2) +
    scale_colour_manual(values = c(`Library unit` = "grey65", `DMSO mock compound` = "black", Hit = HIT), name = NULL) +
    scale_shape_manual(values = c(`Library unit` = 16, `DMSO mock compound` = 2, Hit = 16), name = NULL) +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.02), breaks = c(0, 0.05, 0.1, 0.2, 0.5, 1)) +
    labs(x = "Early excess over plate median, t \u2264 10 h (max over plate-runs)",
         y = "Post-peak decline, 1 - g(100 h)/max g") + theme_plos(8) +
    theme(legend.position = c(0.78, 0.86), legend.background = element_rect(fill = "white", colour = "grey80"))
  ## raw OD600 curves of the flagged hits against the plate median of library wells
  dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5")
  pick <- data.frame(compound = c("Chicago sky blue 6B", "Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid", "Oxiconazole Nitrate"),
                     layout = c(6, 19, 3, 9))
  pick$panel <- paste0(short_name(pick$compound), ", layout ", pick$layout)
  cur <- dat %>% inner_join(pick, by = c("compound", "layout")) %>% mutate(what = "Compound well")
  med <- dat %>% filter(layout %in% pick$layout, !is_control) %>% group_by(layout, run_id, time_h) %>%
    summarise(od = median(od), .groups = "drop") %>% inner_join(pick %>% select(layout, panel), by = "layout", relationship = "many-to-many") %>%
    mutate(what = "Plate median of library wells")
  cc <- bind_rows(cur, med) %>% mutate(panel = factor(panel, levels = unique(pick$panel)))
  pC <- ggplot(cc, aes(time_h, od, group = paste(run_id, what), colour = what, linetype = what)) +
    geom_vline(xintercept = 60, colour = "grey80", linewidth = 0.3) + geom_line(linewidth = 0.45) +
    facet_wrap(~panel, nrow = 1) +
    scale_colour_manual(values = c(`Compound well` = HIT, `Plate median of library wells` = "grey40"), name = NULL) +
    scale_linetype_manual(values = c(`Compound well` = "solid", `Plate median of library wells` = "dashed"), name = NULL) +
    scale_x_continuous(breaks = c(0, 50, 100)) +
    labs(x = "Time (h)", y = "Raw OD600") + theme_plos(8) + theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0))
  ## zaltoprofen (layout 18, edge row A) against the other library wells of row A and the plate median
  z <- dat %>% filter(layout == 18, !is_control) %>%
    arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>% mutate(g = od - od[1]) %>% ungroup()
  zz <- bind_rows(
    z %>% filter(compound == "Zaltoprofen") %>% select(run_id, time_h, g) %>% mutate(what = "Zaltoprofen (A10)"),
    z %>% filter(row == "A", compound != "Zaltoprofen") %>% group_by(run_id, time_h) %>% summarise(g = median(g), .groups = "drop") %>%
      mutate(what = "Median of the other row-A wells"),
    z %>% group_by(run_id, time_h) %>% summarise(g = median(g), .groups = "drop") %>% mutate(what = "Plate median of library wells")) %>%
    mutate(run = sub("L18_r", "Layout 18, plate-run ", run_id),
           what = factor(what, levels = c("Zaltoprofen (A10)", "Median of the other row-A wells", "Plate median of library wells")))
  zpos <- prim$position[prim$compound == "Zaltoprofen"][1]
  levels(zz$what)[1] <- paste0("Zaltoprofen (", substr(zpos, 3, 5), ")")
  pD <- ggplot(zz, aes(time_h, g, colour = what, linetype = what)) + geom_vline(xintercept = 60, colour = "grey80", linewidth = 0.3) +
    geom_line(linewidth = 0.5) + facet_wrap(~run, nrow = 1) +
    scale_colour_manual(values = c(HIT, OK[["blue"]], "grey40"), name = NULL) +
    scale_linetype_manual(values = c("solid", "solid", "dashed"), name = NULL) +
    scale_x_continuous(breaks = c(0, 50, 100)) +
    labs(x = "Time (h)", y = "OD600 - OD600(t = 0)") + theme_plos(8) + theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0))
  p <- grid_plos(grid_plos(pA, pB, nrow = 1, labels = c("A", "B"), rel_widths = c(1, 1.15)), pC, pD, ncol = 1,
                 labels = c("", "C", "D"), rel_heights = c(1.15, 1, 1))
  save_plos(p, "S11_Fig", width = 7.5, height = 8.4)
}

## S13: real-data null without self-correction; threshold set on held-out mock compounds ---------------
if ("13" %in% W) {
  pv <- bind_rows(mck %>% transmute(p, a = "Primary analysis"),
                  R2$loo %>% filter(unit_type == "mock") %>% transmute(p, a = "Mock well left out of\nits own row/column effects"),
                  R2$dmso %>% filter(unit_type == "mock") %>% transmute(p, a = "Tested against corrected\nDMSO controls of the run")) %>%
    mutate(a = factor(a, levels = unique(a)))
  lab <- pv %>% group_by(a) %>% summarise(t = sprintf("P < 0.05: %.1f%%\nP < 0.01: %.1f%%", 100 * mean(p < 0.05), 100 * mean(p < 0.01)), .groups = "drop")
  pA <- ggplot(pv, aes(p)) + geom_histogram(aes(y = after_stat(density)), breaks = seq(0, 1, 0.05), fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = REFL) +
    geom_text(data = lab, aes(x = 0.97, y = Inf, label = t), hjust = 1, vjust = 1.2, size = 2.5, lineheight = 0.9) +
    facet_wrap(~a, nrow = 1) + labs(x = "Nominal P-value of the 304 DMSO mock compounds", y = "Density") + theme_plos(8)
  tg <- read.csv(file.path(TAB, "r2_B_threshold_grid.csv"))
  tl <- bind_rows(data.frame(threshold = tg$threshold, n = tg$library_calls, what = "Library calls (FDR < 0.05 and effect \u2265 threshold)"),
                  data.frame(threshold = tg$threshold, n = tg$mock_absdev_ge, what = "Mock compounds with |mean - 1| \u2265 threshold"),
                  data.frame(threshold = tg$threshold, n = tg$mock_embedded_calls, what = "Mock compounds called"))
  pB <- ggplot(tl, aes(threshold, n, colour = what, shape = what)) + geom_vline(xintercept = 0.2, linetype = "dashed", colour = REFL) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
    scale_colour_manual(values = c(HIT, "black", "grey55"), breaks = unique(tl$what), name = NULL) +
    scale_shape_manual(values = c(16, 2, 4), breaks = unique(tl$what), name = NULL) +
    labs(x = expression("Effect-size threshold on |AUC"[rel] - 1 * "|"), y = "Number of units") + theme_plos(8) +
    theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(-4, 0, 0, 0))
  td <- R2$thr_draws %>% mutate(rule = factor(recode(rule, p99 = "99th percentile of |mean - 1|", sd4 = "4 x SD of the mean"),
                                             levels = c("99th percentile of |mean - 1|", "4 x SD of the mean")))
  pC <- ggplot(td %>% filter(scheme == "half"), aes(thr)) +
    geom_histogram(bins = 40, fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_rug(data = td %>% filter(scheme == "lolo"), colour = OK[["blue"]], linewidth = 0.6, length = unit(0.06, "npc")) +
    geom_vline(xintercept = 0.2, linetype = "dashed", colour = REFL) + facet_wrap(~rule, ncol = 1) +
    labs(x = "Threshold estimated on training mock compounds", y = "Random half-splits") + theme_plos(8)
  p <- grid_plos(pA, grid_plos(pB, pC, nrow = 1, labels = c("B", "C"), rel_widths = c(1.1, 1)), ncol = 1, labels = c("A", ""),
                 rel_heights = c(0.85, 1.15))
  save_plos(p, "S13_Fig", width = 7.5, height = 6.2)
}

## S14: simulation scenarios ---------------------------------------------------------------------------
if ("14" %in% W && file.exists(file.path(TAB, "simulation_grid_summary.csv"))) {
  g <- read.csv(file.path(TAB, "simulation_grid_summary.csv"))
  keep <- c("revised", "legacy_both", "ctrl_median_mt", "bscore_mt", "robust_z_mt", "bscore_classic", "ssmd")
  cols <- c(revised = REV, legacy_both = HIT, ctrl_median_mt = OK[["yellow"]], bscore_mt = OK[["skyblue"]], robust_z_mt = OK[["blue"]],
            bscore_classic = "grey55", ssmd = "grey20")
  sc_lab <- c(`baseline` = "Baseline (hit rate 1.3%)", `hit rate 0.5%` = "Hit rate 0.5%", `hit rate 1.7%` = "Hit rate 1.7%",
              `hit rate 3%` = "Hit rate 3%", `hit rate 6%` = "Hit rate 6%", `offsets x0` = "Layout/run offsets x 0",
              `offsets x0.5` = "Layout/run offsets x 0.5", `offsets x1.5` = "Layout/run offsets x 1.5", `offsets x2` = "Layout/run offsets x 2",
              `2 runs per layout` = "2 plate-runs per layout", `4 runs per layout` = "4 plate-runs per layout",
              `6 runs per layout` = "6 plate-runs per layout", `non-additive edge effect` = "Non-additive edge effect",
              `well bias permuted x2` = "Well bias permuted, x 2")
  g <- g %>% filter(method %in% keep, scenario %in% names(sc_lab)) %>%
    mutate(sc = factor(sc_lab[scenario], levels = rev(sc_lab)), method = factor(method, levels = keep))
  long <- bind_rows(g %>% transmute(sc, method, v = sensitivity, what = "Sensitivity (\u2265 20%)\nat each method's own rule"),
                    g %>% transmute(sc, method, v = fdr_strict, what = "Empirical FDR\nat each method's own rule"),
                    g %>% transmute(sc, method, v = sens_matched_fdr05, what = "Sensitivity at matched\nempirical FDR 5%")) %>%
    mutate(what = factor(what, levels = unique(what)))
  vl <- data.frame(what = factor(levels(long$what)[2], levels = levels(long$what)), x = 0.05)
  p <- ggplot(long, aes(v, sc, colour = method)) + geom_vline(data = vl, aes(xintercept = x), linetype = "dashed", colour = REFL) +
    geom_point(size = 1.5, position = position_dodge(width = 0.6)) + facet_wrap(~what, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = cols, labels = METHOD_SHORT[keep], name = NULL) +
    labs(x = NULL, y = NULL) + theme_plos(8) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
  save_plos(p, "S14_Fig", width = 7.5, height = 6.4)
}

## S15: 0-60 h and 0-100 h windows side by side ---------------------------------------------------------
if ("15" %in% W) {
  w <- R2$win %>% mutate(status = case_when(call_60 & call_100 ~ "Called in both windows", call_60 ~ "Called over 0-60 h only",
                                            call_100 ~ "Called over 0-100 h only", TRUE ~ "Not called"))
  w$status <- factor(w$status, levels = c("Called in both windows", "Called over 0-60 h only", "Called over 0-100 h only", "Not called"))
  scol <- c(`Called in both windows` = HIT, `Called over 0-60 h only` = OK[["blue"]], `Called over 0-100 h only` = OK[["green"]], `Not called` = "grey70")
  rho <- cor(w$mean_rel_60, w$mean_rel_100, method = "spearman")
  pA <- ggplot(w %>% arrange(status != "Not called"), aes(mean_rel_60, mean_rel_100, colour = status)) +
    geom_abline(linetype = "dashed", colour = REFL) + geom_hline(yintercept = 0.8, linetype = "dotted", colour = REFL) +
    geom_vline(xintercept = 0.8, linetype = "dotted", colour = REFL) + geom_point(size = 0.8) +
    annotate("text", x = 0.02, y = 1.45, hjust = 0, size = 2.6, label = sprintf("Spearman ρ = %.2f", rho)) +
    scale_colour_manual(values = scol, name = NULL) + coord_cartesian(xlim = c(0, 1.5), ylim = c(0, 1.5)) +
    labs(x = expression("Mean AUC"[rel] ~ "over 0-60 h"), y = expression("Mean AUC"[rel] ~ "over 0-100 h")) + theme_plos(8) +
    theme(legend.position = c(0.72, 0.18), legend.background = element_rect(fill = "white", colour = "grey80"))
  kcl <- c("growth arrest (no growth by 100 h)" = "Arrest", "persistent partial inhibition (reduced yield at 100 h)" = "Partial",
           "delayed or slower growth, full yield recovered by 100 h" = "Delayed, recovered")
  h <- w %>% filter(call_60 | call_100) %>% mutate(cls = ifelse(is.na(kinetic_class), "Not a 0-60 h hit", kcl[kinetic_class]),
                                                    lab = paste0(short_name(compound), " (L", layout, ")")) %>% arrange(mean_rel_60)
  h$lab <- factor(h$lab, levels = rev(h$lab))
  hl <- bind_rows(h %>% transmute(lab, cls, v = mean_rel_60, call = call_60, win = "0-60 h"),
                  h %>% transmute(lab, cls, v = mean_rel_100, call = call_100, win = "0-100 h"))
  pB <- ggplot(hl, aes(v, lab)) + geom_vline(xintercept = c(0.8, 1), linetype = c("dashed", "dotted"), colour = REFL) +
    geom_line(aes(group = lab), colour = "grey60", linewidth = 0.3) +
    geom_point(aes(shape = win, fill = call), size = 1.7, colour = "black", stroke = 0.3) +
    scale_shape_manual(values = c(`0-60 h` = 21, `0-100 h` = 24), name = "Window") +
    scale_fill_manual(values = c(`TRUE` = HIT, `FALSE` = "white"), labels = c("Not called", "Called"), name = NULL) +
    guides(fill = guide_legend(override.aes = list(shape = 21))) +
    labs(x = expression("Mean AUC"[rel]), y = NULL) + theme_plos(8) + theme(legend.position = "right", axis.text.y = element_text(size = 6.5))
  p <- grid_plos(pA, pB, nrow = 1, rel_widths = c(1, 1.15))
  save_plos(p, "S15_Fig", width = 7.5, height = 4.6)
}

## S16: fixed well positions -----------------------------------------------------------------------------
if ("16" %in% W) {
  dp <- read.csv(file.path(TAB, "r2_F_duplicate_pairs.csv"))
  sp <- read.csv(file.path(TAB, "r2_F_same_drug_pairs.csv")) %>% group_by(stem) %>% filter(n() == 2) %>% arrange(stem, layout) %>%
    summarise(compound = paste(short_name(compound), collapse = " / "), a = mean_rel[1], b = mean_rel[2], ca = call[1], cb = call[2], .groups = "drop")
  pr <- bind_rows(dp %>% transmute(lab = sprintf("%s (L%d %s / L%d %s)", short_name(compound), layout_1, substr(position_1, 3, 5),
                                                 layout_2, substr(position_2, 3, 5)), a = mean_rel_1, b = mean_rel_2,
                                   called = ifelse(call_1 | call_2, ifelse(call_1 & call_2, "Both called", "One copy called"), "Neither called"),
                                   type = "Same compound, two layouts"),
                  sp %>% transmute(lab = compound, a, b, called = ifelse(ca | cb, ifelse(ca & cb, "Both called", "One copy called"), "Neither called"),
                                   type = "Enantiomers, salts or synonyms"))
  pA <- ggplot(pr, aes(a, b)) + geom_abline(linetype = "dashed", colour = REFL) +
    annotate("rect", xmin = 0, xmax = 0.8, ymin = 0, ymax = 0.8, fill = "grey93") +
    geom_point(aes(shape = type, colour = called), size = 1.8) +
    geom_text_repel(data = pr %>% filter(abs(a - b) > 0.08 | pmin(a, b) < 0.9), aes(label = lab), size = 2.3, seed = 4,
                    segment.size = 0.2, min.segment.length = 0) +
    scale_colour_manual(values = c(`Both called` = HIT, `One copy called` = OK[["blue"]], `Neither called` = "black"), name = NULL) +
    scale_shape_manual(values = c(`Same compound, two layouts` = 16, `Enantiomers, salts or synonyms` = 2), name = NULL) +
    coord_equal(xlim = c(0.4, 1.12), ylim = c(0.4, 1.12)) +
    labs(x = expression("Mean AUC"[rel] ~ ", first copy"), y = expression("Mean AUC"[rel] ~ ", second copy")) + theme_plos(8) +
    theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "horizontal")
  st <- R2$stress %>% pivot_longer(c(median_shift, p95_shift), names_to = "q", values_to = "v") %>%
    mutate(q = recode(q, median_shift = "Median", p95_shift = "95th percentile"))
  pB <- ggplot(st, aes(k, v, linetype = q)) + geom_hline(yintercept = 0.2, linetype = "dotted", colour = REFL) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.005), breaks = c(0, 0.01, 0.03, 0.1, 0.3, 1)) +
    scale_x_continuous(breaks = c(1, 2, 3, 6, 9)) + scale_linetype_manual(values = c(Median = "solid", `95th percentile` = "dashed"), name = NULL) +
    labs(x = "Other layouts with a strong inhibitor at the same well", y = expression("Change in mean AUC"[rel] ~ "of an inactive unit")) +
    theme_plos(8) + theme(legend.position = "bottom")
  p <- grid_plos(pA, pB, nrow = 1, rel_widths = c(1.3, 1))
  save_plos(p, "S16_Fig", width = 7.5, height = 4.4)
}

## S17: external potency data ---------------------------------------------------------------------------------
if ("17" %in% W) {
  ex <- read.csv(file.path(TAB, "r2_external_chembl_compounds.csv")) %>%
    mutate(grp = ifelse(called, "Called in this screen", "Not called"), ref = ifelse(R1, "Antifungal (R1)", ifelse(R2, "Antiseptic (R2)", "Other")))
  p <- ggplot(ex, aes(median_uM, mean_rel)) +
    annotate("rect", xmin = 0.01, xmax = 10, ymin = -Inf, ymax = Inf, fill = "grey94") +
    geom_vline(xintercept = 10, linetype = "dashed", colour = REFL) + geom_hline(yintercept = 0.8, linetype = "dotted", colour = REFL) +
    geom_errorbarh(aes(xmin = min_uM, xmax = max_uM), height = 0, colour = "grey75", linewidth = 0.3) +
    geom_point(aes(colour = grp, shape = ref), size = 1.9) +
    geom_text_repel(data = ex %>% filter(median_uM <= 10 | called | R1 | R2), aes(label = short_name(compound)), size = 2.3, seed = 5,
                    segment.size = 0.2, max.overlaps = 40, min.segment.length = 0) +
    scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000), labels = c("0.01", "0.1", "1", "10", "100", "1000")) +
    scale_colour_manual(values = c(`Called in this screen` = HIT, `Not called` = "black"), name = NULL) +
    scale_shape_manual(values = c(`Antifungal (R1)` = 17, `Antiseptic (R2)` = 15, Other = 16), name = NULL) +
    annotate("text", x = 0.012, y = 1.13, hjust = 0, size = 2.5, label = "Median published potency ≤ 10 µM\n(concentration of the screen)") +
    labs(x = "Median published MIC/IC50/GI50 in S. cerevisiae, wild-type or reference strains (µM; range over records)",
         y = expression("Mean AUC"[rel] ~ "in this screen")) + theme_plos(8) + theme(legend.position = "right")
  save_plos(p, "S17_Fig", width = 7.5, height = 4.6)
}
