## =============================================================================
## 10_figures_main.R  -  main figures of the revised manuscript (PLOS ONE)
##   Fig1  analysis and evaluation workflow
##   Fig2  sources of technical variation and effect of normalization
##   Fig3  p-value distributions: compounds vs DMSO mock compounds, legacy vs revised
##   Fig4  data-calibrated simulation
##   Fig5  spike-in benchmark on real growth curves
##   Fig6  screen results: volcano plot and kinetic profiles of the hits
## Usage: Rscript 10_figures_main.R [fig numbers...]   (default: all)
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
source("Continuacion_2026/Revision_PLOSONE/R/fig_style.R")
suppressMessages(library(ggrepel))
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
which_figs <- commandArgs(trailingOnly = TRUE); if (!length(which_figs)) which_figs <- as.character(1:6)

## ---------------------------------------------------------------- Fig 1 -----------
if ("1" %in% which_figs) {
  bx <- data.frame(
    lane = c(rep("a", 6), rep("b", 5)),
    x = c(rep(2.1, 6), rep(5.95, 5)),
    y = c(6, 5, 4, 3, 2, 1, 5.6, 4.6, 3.6, 2.6, 1.6),
    fill = c(OK[["skyblue"]], "grey90", OK[["yellow"]], OK[["yellow"]], OK[["blue"]], OK[["green"]],
             rep("grey95", 5)),
    col = c("black", "black", "black", "black", "white", "white", rep("black", 5)),
    label = c(
      "1  Raw data: 19 plate layouts (80 compound wells + 16 DMSO\ncontrol wells in columns 1 and 12); 60 plate-runs (3-4 per\nlayout, different days); OD600 read hourly for 100 h",
      "2  Pre-processing: subtract the t = 0 reading of each well, floor at 0;\nAUC and kinetic parameters on 0-60 h (61 readings)",
      "3  Within-run positional correction: additive median polish of the\nfull 8 x 12 plate (control columns included);\nAUC_rel = 1 + residual / overall effect",
      "4  Well-position correction: subtract the median deviation observed\nat the same well position in the plate-runs of the other layouts",
      "5  Inference: test unit = compound well; one AUC_rel per plate-run;\nmoderated one-sample t-test (limma) of AUC_rel - 1, i.e. against\nthe plate centre; Benjamini-Hochberg FDR over 1,520 compound units",
      "6  Candidate hits: FDR < 0.05 and |AUC_rel - 1| >= 0.20;\nkinetic classification (0-100 h); t = 0 absorbance and\ncurve-shape flags for optical or precipitation artefacts",
      "Real-data null: 304 DMSO mock compounds through\nthe identical procedure; leave-one-out correction;\neffect threshold set on held-out mock compounds",
      "Spike-ins of known amplitude, lag or rate\neffects into real growth curves",
      "Data-calibrated simulation of the screen (1,000\nscreens; 14 scenarios); comparison of methods\nat their own rules and at matched FDR",
      "Pharmacological reference set (30 antifungals,\n16 antiseptics) and published potencies\nin S. cerevisiae (ChEMBL)",
      "Sensitivity analyses: plate-run sets, time windows,\nnormalizations, cut-offs, duplicated compounds,\nBayesian model"),
    w = c(rep(4.0, 6), rep(3.3, 5)), h = c(rep(0.82, 6), rep(0.78, 5)))
  arr <- data.frame(x = 2.1, xend = 2.1, y = 6:2 - 0.41, yend = 5:1 + 0.41)
  p1 <- ggplot() +
    geom_rect(data = bx, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = I(fill)),
              colour = "grey30", linewidth = 0.3) +
    geom_text(data = bx, aes(x = x - w / 2 + 0.08, y = y, label = label, colour = I(col)), hjust = 0, size = 2.75,
              lineheight = 0.95) +
    geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), arrow = arrow(length = unit(0.12, "cm")),
                 linewidth = 0.4) +
    annotate("text", x = 2.1, y = 6.65, label = "Analysis", fontface = "bold", size = 3.3) +
    annotate("text", x = 5.95, y = 6.35, label = "Evaluation of the analysis",
             fontface = "bold", size = 3.3) +
    coord_cartesian(xlim = c(0.05, 7.65), ylim = c(0.5, 6.85), expand = FALSE) +
    theme_void()
  save_plos(p1, "Fig1", width = 7.5, height = 5.2)
}

## ---------------------------------------------------------------- Fig 2 -----------
if ("2" %in% which_figs) {
  ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5")
  inv <- read.csv(file.path(TAB, "run_inventory.csv"))
  qc <- read.csv(file.path(TAB, "S_run_QC.csv"))
  qc$status <- ifelse(qc$used_original, "Used in first analysis", "Recorded, not used")
  qc$status[qc$layout %in% c(1, 18) & qc$used_original] <- "Used, then layout excluded"
  pA <- ggplot(qc, aes(factor(layout), ctrl_median, shape = status, colour = status)) +
    geom_point(size = 1.8, stroke = 0.6, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_shape_manual(values = c("Used in first analysis" = 16, "Used, then layout excluded" = 17,
                                  "Recorded, not used" = 1), name = NULL) +
    scale_colour_manual(values = c("Used in first analysis" = OK[["blue"]], "Used, then layout excluded" = HIT,
                                   "Recorded, not used" = "black"), name = NULL) +
    labs(x = "Plate layout", y = "Median control AUC (0-60 h)") + theme_plos() +
    theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0)) +
    guides(shape = guide_legend(nrow = 2), colour = guide_legend(nrow = 2))
  rel <- ws %>% group_by(run_id) %>% mutate(rel = auc60 / median(auc60[!is_control])) %>% ungroup()
  bycol <- rel %>% group_by(run_id, col, is_control) %>% summarise(m = median(rel), .groups = "drop")
  pB <- ggplot(bycol, aes(factor(col), m, fill = is_control)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.3) + geom_hline(yintercept = 1, linetype = "dashed", colour = REFL) +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = OK[["skyblue"]]), labels = c("Compound wells", "DMSO control wells"),
                      name = NULL) +
    coord_cartesian(ylim = c(0.6, 1.35)) +
    labs(x = "Plate column", y = "AUC / plate median of compound wells") + theme_plos() +
    theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0))
  byrow <- rel %>% filter(!is_control) %>% group_by(run_id, row) %>% summarise(m = median(rel), .groups = "drop")
  pC <- ggplot(byrow, aes(row, m)) + geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = REFL) + coord_cartesian(ylim = c(0.6, 1.35)) +
    labs(x = "Plate row (compound wells)", y = "AUC / plate median") + theme_plos()
  vc <- read.csv(file.path(TAB, "S_variance_components_normalized.csv"))
  lab <- c(raw = "Raw AUC", ctrl_median = "Control median", medoid = "Single control well",
           bscore10_ctrl = "First analysis: B-score (8x10)\n+ control median", rz_ctrl = "Control robust z",
           plate_median = "Plate median", rz_plate = "Plate robust z", bscore_classic = "Classical B-score",
           bscore12_plate = "Full-plate median polish", bscore12_wc = "Revised: full plate\n+ well correction")
  vc <- vc %>% filter(model %in% names(lab)) %>%
    mutate(model = factor(lab[model], levels = rev(lab)),
           component = factor(recode(component, layout_f = "Layout", run_f = "Plate-run", unit_f = "Compound well (reproducible)",
                                     Residual = "Residual"), levels = c("Layout", "Plate-run", "Compound well (reproducible)", "Residual")))
  pD <- ggplot(vc, aes(model, pct, fill = component)) + geom_col(width = 0.75, colour = "grey30", linewidth = 0.2) +
    coord_flip() + scale_fill_manual(values = c(Layout = OK[["blue"]], `Plate-run` = OK[["skyblue"]],
                                                `Compound well (reproducible)` = OK[["yellow"]], Residual = "grey85"), name = NULL) +
    labs(x = NULL, y = "% of variance of inactive compound wells") + theme_plos() +
    theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
  bm <- read.csv(file.path(TAB, "normalization_benchmark_partA.csv")) %>% filter(!is.na(mock_p05_pct), method %in% names(lab)) %>%
    mutate(method = factor(lab[method], levels = rev(lab)), rev = grepl("^Revised", method))
  pE <- ggplot(bm, aes(method, mock_p05_pct, fill = rev)) + geom_col(width = 0.7, colour = "grey30", linewidth = 0.2) +
    geom_hline(yintercept = 5, linetype = "dashed", colour = REFL) + coord_flip() +
    scale_fill_manual(values = c(`FALSE` = "grey80", `TRUE` = REV), guide = "none") +
    labs(x = NULL, y = "DMSO mock compounds with P < 0.05 (%)") + theme_plos()
  top <- grid_plos(pA, pB, nrow = 1, labels = c("A", "B"), rel_widths = c(1.15, 1))
  mid <- grid_plos(pC, pE, nrow = 1, labels = c("C", "D"), rel_widths = c(0.75, 1.25))
  p2 <- grid_plos(top, mid, pD, ncol = 1, labels = c("", "", "E"), rel_heights = c(1.05, 1, 1.25))
  save_plos(p2, "Fig2", width = 7.5, height = 8.6)
}

## ---------------------------------------------------------------- Fig 3 -----------
if ("3" %in% which_figs) {
  pv <- read.csv(file.path(TAB, "pvalues_all_models.csv")) %>%
    mutate(model = factor(model, levels = c("Legacy per-layout ANOVA", "Legacy per-compound LMM", "Revised moderated t"),
                          labels = c("First analysis: per-layout ANOVA", "First analysis: per-compound LMM", "Revised moderated t-test")),
           set = factor(set, levels = c("Compounds", "Mock compounds (DMSO)"),
                        labels = c("Compound wells", "DMSO mock compounds")))
  lab <- pv %>% group_by(model, set) %>% summarise(n = n(), f = 100 * mean(p < 0.05), .groups = "drop") %>%
    mutate(txt = ifelse(grepl("^First", model) & set == "Compound wells",
                        sprintf("%s tests of 1,360 wells\n(duplicates pooled by name)\nP < 0.05: %.1f%%", prettyNum(n, big.mark = ","), f),
                        sprintf("n = %s\nP < 0.05: %.1f%%", prettyNum(n, big.mark = ","), f)))
  p3 <- ggplot(pv, aes(p)) +
    geom_histogram(aes(y = after_stat(density)), breaks = seq(0, 1, 0.05), fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = REFL) +
    geom_text(data = lab, aes(x = 0.97, y = Inf, label = txt), hjust = 1, vjust = 1.2, size = 2.8, lineheight = 0.9) +
    facet_grid(set ~ model, scales = "free_y") +
    labs(x = "Nominal P-value", y = "Density") + theme_plos()
  save_plos(p3, "Fig3", width = 7.5, height = 4.2)
}

## ---------------------------------------------------------------- Fig 4 -----------
if ("4" %in% which_figs) {
  sims <- readRDS(file.path(OUT, "data/simulation_results.rds"))
  keep <- c("revised", "revised_noWC", "legacy_both", "ctrl_median_mt", "bscore_mt", "robust_z_mt",
            "bscore_classic", "robust_z", "ssmd", "preliminary")
  keepA <- c("revised", "legacy_both", "ctrl_median_mt", "bscore_mt", "robust_z_mt", "bscore_classic")
  cols <- c(revised = REV, revised_noWC = "#7FCFB9", legacy_both = HIT, ctrl_median_mt = "#C9B800", bscore_mt = OK[["skyblue"]],
            robust_z_mt = OK[["blue"]], bscore_classic = "grey60", robust_z = "grey40", ssmd = "black", preliminary = "grey80")
  shp <- c(revised = 16, revised_noWC = 16, legacy_both = 17, ctrl_median_mt = 15, bscore_mt = 15, robust_z_mt = 15,
           bscore_classic = 18, robust_z = 18, ssmd = 18, preliminary = 18)
  sc_col <- scale_colour_manual(values = cols, breaks = keep, labels = METHOD_SHORT[keep], name = NULL)
  sc_shp <- scale_shape_manual(values = shp, breaks = keep, labels = METHOD_SHORT[keep], name = NULL)
  pw <- sims %>% filter(method %in% keepA) %>% select(method, iter, s_0_20, s_20_40, s_40_60, s_60_80, s_80_100) %>%
    pivot_longer(starts_with("s_"), names_to = "bin", values_to = "sens") %>%
    mutate(mid = c(s_0_20 = 10, s_20_40 = 30, s_40_60 = 50, s_60_80 = 70, s_80_100 = 90)[bin]) %>%
    group_by(method, mid) %>% summarise(m = mean(sens, na.rm = TRUE), .groups = "drop")
  pA <- ggplot(pw, aes(mid, m, colour = method, shape = method)) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
    sc_col + sc_shp +
    scale_x_continuous(breaks = c(10, 30, 50, 70, 90), labels = c("0-20", "20-40", "40-60", "60-80", "80-100"),
                       expand = expansion(mult = c(0.06, 0.1))) +
    labs(x = "True inhibition of AUC (%)", y = "Sensitivity at the method's own rule") + theme_plos() +
    theme(legend.position = "none", plot.margin = margin(5, 10, 5, 5))
  sm <- sims %>% filter(method %in% keep) %>% group_by(method) %>%
    summarise(sens = mean(sens20), fdr = mean(fdr_strict), fdr_lo = quantile(fdr_strict, 0.1),
              fdr_hi = quantile(fdr_strict, 0.9), ms = mean(sens_fdr05), ms_lo = quantile(sens_fdr05, 0.1),
              ms_hi = quantile(sens_fdr05, 0.9), .groups = "drop")
  pB <- ggplot(sm, aes(fdr, sens, colour = method, shape = method)) +
    geom_vline(xintercept = 0.05, linetype = "dashed", colour = REFL) +
    geom_errorbar(aes(xmin = fdr_lo, xmax = fdr_hi), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 2.2) +
    sc_col + sc_shp +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.003), breaks = c(0, 0.01, 0.05, 0.2, 0.5, 1),
                       labels = c("0", "0.01", "0.05", "0.2", "0.5", "1")) +
    labs(x = "Empirical FDR at the method's own rule\n(mean; bars, 10th-90th percentile)", y = "Sensitivity for >= 20% inhibition") +
    theme_plos() + theme(legend.position = "right")
  ## panel C ranks units by each method's score (not its cut-off): drop the cut-off from the label
  lab_score <- sub(" [|].*$", "", METHOD_SHORT[keep]); lab_score[keep == "preliminary"] <- "Single well + ANOVA"
  names(lab_score) <- keep
  sm$lab <- factor(lab_score[sm$method], levels = rev(lab_score))
  pC <- ggplot(sm, aes(ms, lab, colour = method, shape = method)) +
    geom_errorbar(aes(xmin = ms_lo, xmax = ms_hi), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 2.2) +
    sc_col + sc_shp + coord_cartesian(xlim = c(0, 1)) +
    labs(x = "Sensitivity for >= 20% inhibition at a matched empirical FDR of 5%\n(units ranked by each method's score; oracle cut-off per simulated screen; mean and 10th-90th percentile)",
         y = NULL) + theme_plos() + theme(legend.position = "none")
  p4 <- grid_plos(grid_plos(pA, pB, nrow = 1, rel_widths = c(0.75, 1.35), labels = c("A", "B")), pC, ncol = 1,
                  labels = c("", "C"), rel_heights = c(1, 0.85))
  save_plos(p4, "Fig4", width = 7.5, height = 6.2)
}

## ---------------------------------------------------------------- Fig 5 -----------
if ("5" %in% which_figs) {
  sp <- readRDS(file.path(OUT, "data/spikein_results.rds"))
  M5 <- intersect(c("revised", "legacy_both", "ctrl_median_mt", "bscore_mt", "robust_z"), unique(sp$method))
  b <- sp %>% filter(stat == "auc60", method %in% M5) %>%
    mutate(bin = cut(I60, c(-Inf, seq(0.1, 0.9, 0.1), Inf), labels = FALSE)) %>%
    group_by(type, method, bin) %>% summarise(I = mean(I60), sens = mean(called, na.rm = TRUE), n = n(), .groups = "drop") %>%
    filter(n >= 10)
  b$type <- factor(b$type, levels = c("amplitude", "lag", "rate"), labels = c("Amplitude (yield)", "Lag extension", "Rate reduction"))
  pA <- ggplot(b, aes(100 * I, sens, colour = method)) + geom_line(linewidth = 0.6) + geom_point(size = 1.1) +
    facet_wrap(~type, nrow = 1) +
    scale_colour_manual(values = c(revised = REV, legacy_both = HIT, ctrl_median_mt = "#C9B800", bscore_mt = OK[["skyblue"]],
                                   robust_z = "grey40"), breaks = M5, labels = METHOD_SHORT[M5], name = NULL) +
    labs(x = "Realized reduction of AUC 0-60 h (%)", y = "Sensitivity") + theme_plos() + theme(legend.position = "top")
  st_lab <- c(auc60 = "AUC 0-60 h", auc100 = "AUC 0-100 h", auc_l = "Logistic AUC", k = "Logistic k",
              r = "Logistic r", mu_max = "Max. growth rate", lag = "Tangent lag", t_thr = "Time to ΔOD 0.1", od60 = "ΔOD at 60 h")
  a <- sp %>% filter(method == "revised_FDR") %>% group_by(type, stat, iter) %>% summarise(auroc = auroc[1], .groups = "drop") %>%
    group_by(type, stat) %>% summarise(auroc = mean(auroc), .groups = "drop") %>%
    mutate(stat = factor(st_lab[stat], levels = rev(st_lab)),
           type = factor(type, levels = c("amplitude", "lag", "rate"), labels = c("Amplitude", "Lag", "Rate")))
  pB <- ggplot(a, aes(type, stat, fill = auroc)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", auroc), colour = auroc > 0.8), size = 2.8) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_fill_gradient(low = "grey95", high = OK[["blue"]], limits = c(0.45, 1), oob = scales::squish, name = "AUROC") +
    labs(x = "Spiked effect", y = NULL) + theme_plos() + theme(legend.position = "right")
  p5 <- grid_plos(pA, pB, ncol = 1, rel_heights = c(1, 1.1))
  save_plos(p5, "Fig5", width = 7.5, height = 6)
}

## ---------------------------------------------------------------- Fig 6 -----------
if ("6" %in% which_figs) {
  prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
  kin <- read.csv(file.path(TAB, "hits_kinetic_classes.csv"))
  hits <- prim %>% filter(call) %>% arrange(mean_rel) %>% mutate(no = row_number())
  pthr <- max(prim$p[prim$unit_type == "compound" & prim$fdr < 0.05])
  d <- prim %>% mutate(grp = case_when(call ~ "Hit", unit_type == "mock" ~ "DMSO mock compound", TRUE ~ "Compound"))
  d$no <- hits$no[match(d$unit, hits$unit)]
  pA <- ggplot(d %>% arrange(grp == "Hit"), aes(mean_rel - 1, -log10(p), colour = grp, shape = grp, size = grp)) +
    geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", colour = REFL, linewidth = 0.3) +
    geom_hline(yintercept = -log10(pthr), linetype = "dotted", colour = REFL, linewidth = 0.4) +
    geom_point(alpha = 0.8) +
    geom_text_repel(data = d %>% filter(grp == "Hit"), aes(label = no), size = 2.9, colour = "black",
                    max.overlaps = 50, min.segment.length = 0, segment.size = 0.2, seed = 3, box.padding = 0.15) +
    scale_colour_manual(values = c(Compound = "grey65", `DMSO mock compound` = "black", Hit = HIT), name = NULL) +
    scale_shape_manual(values = c(Compound = 16, `DMSO mock compound` = 2, Hit = 16), name = NULL) +
    scale_size_manual(values = c(Compound = 0.7, `DMSO mock compound` = 0.9, Hit = 1.6), name = NULL) +
    labs(x = expression("Mean AUC"[rel] - 1), y = expression(-log[10] ~ "(moderated P-value)")) +
    theme_plos() + theme(legend.position = c(0.83, 0.85), legend.background = element_rect(fill = "white", colour = "grey80"))
  ## cumulative relative growth R(t) = int_0^t g_hit / int_0^t g_plate-median, per run, averaged
  dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id != "L01_r5")
  ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
    mutate(unit = ifelse(is_control, NA, sprintf("L%02d_%s", layout, position)))
  dat <- dat %>% left_join(ws %>% select(run_id, well_idx, unit), by = c("run_id", "well_idx")) %>%
    arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>%
    mutate(g = pmax(od - od[1], 0), cg = c(0, cumsum(diff(time_h) * (head(g, -1) + tail(g, -1)) / 2))) %>% ungroup()
  ref <- dat %>% filter(!is_control) %>% group_by(run_id, time_h) %>% summarise(cref = median(cg), .groups = "drop")
  hc <- dat %>% filter(unit %in% hits$unit) %>% left_join(ref, by = c("run_id", "time_h")) %>%
    mutate(tt = round(time_h)) %>% filter(tt >= 10) %>% group_by(unit, tt) %>% summarise(R = mean(cg / cref), .groups = "drop") %>%
    left_join(hits %>% select(unit, compound, no, mean_rel), by = "unit") %>%
    left_join(kin %>% select(unit, kinetic_class), by = "unit")
  cls <- c("growth arrest (no growth by 100 h)" = "Growth arrest",
           "persistent partial inhibition (reduced yield at 100 h)" = "Persistent partial\ninhibition",
           "delayed or slower growth, full yield recovered by 100 h" = "Delayed growth,\nrecovered by 100 h")
  hc$cls <- factor(cls[hc$kinetic_class], levels = cls)
  ## markers: * curve-shape or t = 0 absorbance flag (S12 Fig); † call depends on the positional correction
  fl <- readRDS(file.path(OUT, "data/r2_robustness.rds"))$flags
  mk <- with(fl, paste0(ifelse(any_flag, "*", ""), ifelse(position_dependent, "†", "")))[match(hc$unit, fl$unit)]
  hc$lab <- paste0(hc$no, "  ", short_name(hc$compound), ifelse(mk == "", "", paste0(" ", mk)))
  ord <- hc %>% distinct(lab, cls, mean_rel) %>% arrange(cls, mean_rel)
  hc$lab <- factor(hc$lab, levels = rev(ord$lab))
  pB <- ggplot(hc, aes(tt, lab, fill = pmin(R, 1.3))) + geom_raster() +
    geom_vline(xintercept = 60, linetype = "dashed", colour = "black", linewidth = 0.3) +
    facet_grid(cls ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = c("#2D004B", "#542788", "#8073AC", "#B2ABD2", "#F7F7F7", "#92C5DE", "#2166AC"),
                         values = scales::rescale(c(0, 0.2, 0.4, 0.6, 1, 1.15, 1.3)), limits = c(0, 1.3),
                         name = "Cumulative growth\nrelative to plate") +
    scale_x_continuous(breaks = seq(10, 100, 10), expand = c(0, 0)) +
    labs(x = "Time (h)", y = NULL) + theme_plos() +
    theme(strip.text.y = element_text(angle = 0, hjust = 0), legend.position = "right", panel.spacing = unit(0.15, "lines"))
  p6 <- grid_plos(pA, pB, ncol = 1, rel_heights = c(0.85, 1.25))
  save_plos(p6, "Fig6", width = 7.5, height = 8.6)
}
