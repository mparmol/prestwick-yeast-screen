## =============================================================================
## fig_style.R  -  common figure style for the PLOS ONE revision
## Okabe-Ito palette without orange/vermilion (agreed with the co-author in July 2026):
##   hits / highlighted negative = purple #CC79A7 ; thresholds = dark grey #555555 ;
##   proposed/revised method = green #009E73 ; others blue / sky blue / yellow / grey.
## PLOS ONE figure specifications: width <= 7.5 in (19.05 cm), height <= 8.75 in,
## text 8-12 pt, TIFF with LZW compression, 300-600 dpi, RGB.
## =============================================================================
suppressMessages({library(ggplot2); library(cowplot); library(dplyr); library(tidyr)})
OK <- c(green = "#009E73", blue = "#0072B2", skyblue = "#56B4E9", purple = "#CC79A7",
        yellow = "#F0E442", grey = "#BBBBBB", darkgrey = "#555555", black = "#000000")
HIT <- OK[["purple"]]; REV <- OK[["green"]]; REFL <- OK[["darkgrey"]]
FIG_DIR <- "Continuacion_2026/Revision_PLOSONE/output/figs"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

theme_plos <- function(base_size = 9) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(),
          axis.text = element_text(size = base_size - 1, colour = "black"),
          axis.title = element_text(size = base_size),
          legend.title = element_text(size = base_size - 1), legend.text = element_text(size = base_size - 1),
          strip.text = element_text(size = base_size - 1), strip.background = element_rect(fill = "grey95"),
          panel.grid.minor = element_blank(), legend.key.size = unit(0.35, "cm"),
          plot.margin = margin(t = 12, r = 4, b = 3, l = 3))
}
grid_plos <- function(..., labels = "AUTO") {
  cowplot::plot_grid(..., labels = labels, label_size = 11, label_fontface = "bold",
                     label_x = 0, hjust = 0, label_y = 1, vjust = 1)
}
save_plos <- function(p, name, width = 7.5, height = 5, dpi = 600) {
  stopifnot(width <= 7.5, height <= 8.75)
  ggsave(file.path(FIG_DIR, paste0(name, ".tif")), p, width = width, height = height, units = "in",
         dpi = dpi, compression = "lzw", bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = width, height = height, units = "in",
         device = if (capabilities("cairo")) cairo_pdf else "pdf")
  ggsave(file.path(FIG_DIR, paste0("_preview_", name, ".png")), p, width = width, height = height,
         units = "in", dpi = 110, bg = "white")
  cat("saved", name, "\n")
}
short_name <- function(x) {
  x <- sub("^Tiratricol,.*$", "Tiratricol", x)
  x <- sub("^1,8-Dihydroxyanthraquinone$", "Danthron", x)
  x <- sub("^Clomiphene citrate \\(Z,E\\)$", "Clomiphene", x)
  x <- sub(" (hydrochloride|dihydrochloride|nitrate|Nitrate|ethanolamine|bromide|dichloride|lactate|Hydrochloride|sodium salt)$", "", x)
  x
}
METHOD_LABELS <- c(
  revised = "Revised (full-plate + well correction, moderated t, effect >= 20%)",
  revised_noWC = "Revised without well correction",
  revised_noDelta = "Revised without effect-size threshold",
  revised_noWC_noDelta = "Revised, no well correction, no threshold",
  ctrl_median_mt = "Control median + moderated t + 20% (same test)",
  bscore_mt = "B-score + moderated t + 20% (same test)",
  robust_z_mt = "Robust z + moderated t + 20% (same test)",
  legacy_both = "First analysis (ANOVA and LMM, FDR < 0.05)",
  legacy_anova = "First analysis, per-layout ANOVA only",
  legacy_lmm = "First analysis, per-compound LMM only",
  preliminary = "Single reference well + ANOVA, p < 0.05",
  bscore_classic = "Classical B-score, |B| >= 3",
  robust_z = "Plate robust z-score, |z| >= 3",
  ssmd = "SSMD, |SSMD| >= 3")
METHOD_SHORT <- c(revised = "Revised", revised_noWC = "Revised, no well correction",
                  revised_noDelta = "Revised, no 20% floor",
                  revised_noWC_noDelta = "Revised, no well corr./floor",
                  ctrl_median_mt = "Control median + mod. t", bscore_mt = "B-score + mod. t",
                  robust_z_mt = "Robust z + mod. t",
                  legacy_both = "First analysis (ANOVA and LMM)",
                  legacy_anova = "First analysis ANOVA", legacy_lmm = "First analysis LMM",
                  preliminary = "Single well + ANOVA", bscore_classic = "B-score |B|≥3",
                  robust_z = "Robust z |z|≥3", ssmd = "SSMD |SSMD|≥3")
