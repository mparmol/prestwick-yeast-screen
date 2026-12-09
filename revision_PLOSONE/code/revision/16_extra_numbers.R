## =============================================================================
## 16_extra_numbers.R  -  numbers and sentences from the simulation (baseline and scenario grid), the
## spike-in benchmark and the Bayesian model, written to manuscript/build/extra_numbers.json for the
## document builder (no manual transcription). Rewrites the simulation summaries with SDs, percentiles and
## the matched-FDR columns. Supporting items are cited with their ARTICLE numbers (R2).
## =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(jsonlite)})
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
BUILD <- file.path(OUT, "manuscript/build"); dir.create(BUILD, showWarnings = FALSE)
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
fdrf <- function(x) if (x < 0.0005) "< 0.001" else formatC(x, format = "f", digits = 3)
fdrq <- function(x) if (x < 0.0005) "below 0.001" else formatC(x, format = "f", digits = 3)
pctx <- function(x) if (x > 0.99 && x < 1) sprintf("%.1f%%", 100 * x) else sprintf("%.0f%%", 100 * x)
J <- list()

summarise_sims <- function(sims) sims %>% group_by(across(any_of(c("scenario", "method")))) %>%
  summarise(n_iter = n(), true_hits_ge20 = mean(n_true20), calls = mean(n_called),
            sens_sd = sd(sens20), sensitivity = mean(sens20),
            fdr_strict_sd = sd(fdr_strict), fdr_strict_p10 = quantile(fdr_strict, 0.1),
            fdr_strict_p90 = quantile(fdr_strict, 0.9), fdr_strict = mean(fdr_strict),
            fdr_below20 = mean(fdr20), null_call_rate_pct = 100 * mean(null_call_rate),
            auroc_sd = sd(auroc20, na.rm = TRUE), auroc = mean(auroc20, na.rm = TRUE),
            sens_matched_fdr05 = mean(sens_fdr05), sens_matched_fdr05_sd = sd(sens_fdr05),
            sens_matched_fdr05_p10 = quantile(sens_fdr05, 0.1), sens_matched_fdr05_p90 = quantile(sens_fdr05, 0.9),
            thr_matched_fdr05_median = median(thr_fdr05, na.rm = TRUE),
            sens_matched_fdr10 = mean(sens_fdr10), sens_at_revised_k = mean(sens_at_krev),
            sens_0_20 = mean(s_0_20, na.rm = TRUE), sens_20_40 = mean(s_20_40, na.rm = TRUE),
            sens_40_60 = mean(s_40_60, na.rm = TRUE), sens_60_80 = mean(s_60_80, na.rm = TRUE),
            sens_80_100 = mean(s_80_100, na.rm = TRUE), mock_p05 = mean(mock_p05), .groups = "drop")

## ---- baseline simulation ----------------------------------------------------------
sims <- readRDS(file.path(OUT, "data/simulation_results.rds"))
stopifnot("sens_fdr05" %in% names(sims))
sm <- summarise_sims(sims) %>% arrange(fdr_strict)
write.csv(sm %>% mutate(across(where(is.numeric), ~ round(.x, 6))), file.path(TAB, "simulation_summary.csv"), row.names = FALSE)
g <- function(m, v) sm[[v]][sm$method == m]
n_it <- length(unique(sims$iter))
mp <- sims %>% distinct(iter, mock_p05)
rc <- read.csv(file.path(TAB, "real_calls_by_method.csv"))
rcall <- function(m, v = "calls") rc[[v]][rc$method == m]
HY <- c(ctrl_median_mt = "control-median normalization", bscore_mt = "classical B-score", robust_z_mt = "plate robust z-score")
OTH <- c("ctrl_median_mt", "bscore_mt", "robust_z_mt", "bscore_classic", "robust_z", "ssmd", "preliminary", "legacy_both")
mt <- sm %>% filter(method %in% c("revised", OTH)) %>% arrange(desc(sens_matched_fdr05))
best_other <- mt %>% filter(method != "revised") %>% slice(1)
gap <- g("revised", "sens_matched_fdr05") - best_other$sens_matched_fdr05
LAB <- c(ctrl_median_mt = "the control-median normalization with the same test", bscore_mt = "the B-score with the same test",
         robust_z_mt = "the robust z-score with the same test", bscore_classic = "the classical B-score",
         robust_z = "the robust z-score", ssmd = "SSMD", preliminary = "the single-reference-well analysis",
         legacy_both = "the rule of our first analysis")

J$SIM_MOCK_P05 <- sprintf("%.1f%% (median over simulated screens; interquartile range %.1f-%.1f%%)",
                          100 * median(mp$mock_p05), 100 * quantile(mp$mock_p05, .25), 100 * quantile(mp$mock_p05, .75))
p_own <- paste0(
  "The simulated screens were somewhat more difficult than the real one: the proportion of mock compounds with P < 0.05 under the revised procedure was ",
  sprintf("%.1f%%", 100 * median(mp$mock_p05)), " (median over ", format(n_it, big.mark = ","), " screens; interquartile range ",
  sprintf("%.1f-%.1f%%", 100 * quantile(mp$mock_p05, .25), 100 * quantile(mp$mock_p05, .75)), "), against 8.2% in the real screen (S5 Fig, S8 Table). ",
  "With true hits in 1.3% of library wells (on average ", f2(g("revised", "true_hits_ge20"), 1), " wells per screen with an inhibition of at least 20%), ",
  "the revised procedure detected these inhibitions with a sensitivity of ", f2(g("revised", "sensitivity")), " at an empirical FDR of ", fdrf(g("revised", "fdr_strict")),
  " (Table 2, Fig 4). Its sensitivity was ", f2(g("revised", "sens_20_40")), " for inhibitions of 20-40%, ", f2(g("revised", "sens_40_60")),
  " for 40-60% and at least ", f2(min(g("revised", "sens_60_80"), g("revised", "sens_80_100"))), " above 60%. ",
  "Without the effect-size threshold, the empirical FDR rose to ", fdrf(g("revised_noDelta", "fdr_strict")),
  "; without the well-position correction the operating characteristics were nearly unchanged (sensitivity ", f2(g("revised_noWC", "sensitivity")),
  ", FDR ", fdrf(g("revised_noWC", "fdr_strict")), "), because the bias shared by all layouts at a given position is small compared with the layout-specific offsets, which no correction can remove. ",
  "The ANOVA and mixed-model rule of our first analysis controlled the FDR (", fdrf(g("legacy_both", "fdr_strict")),
  ") but had a sensitivity of only ", f2(g("legacy_both", "sensitivity")), " for inhibitions of at least 20% (", f2(g("legacy_both", "sens_20_40")), " and ",
  f2(g("legacy_both", "sens_40_60")), " for inhibitions of 20-40% and 40-60%), because the differences between plate-runs enter the residual variance of a comparison with pooled controls. ",
  "The plate robust z-score with |z| ≥ 3 also controlled the FDR (", fdrf(g("robust_z", "fdr_strict")), ", sensitivity ", f2(g("robust_z", "sensitivity")),
  ") but was less sensitive to inhibitions of 20-40% (", f2(g("robust_z", "sens_20_40")), " versus ", f2(g("revised", "sens_20_40")), "). ",
  "The classical B-score with |B| ≥ 3 and the single-reference-well analysis without multiplicity correction detected nearly every effect, and SSMD with |SSMD| ≥ 3 most of them (sensitivity ",
  f2(g("ssmd", "sensitivity")), "), but at empirical FDRs of ", f2(g("bscore_classic", "fdr_strict")), ", ", f2(g("preliminary", "fdr_strict")), " and ", f2(g("ssmd", "fdr_strict")), ", with ",
  f2(g("bscore_classic", "calls"), 0), ", ", f2(g("preliminary", "calls"), 0), " and ", f2(g("ssmd", "calls"), 0), " calls per screen, respectively.")
hy_txt <- paste0(
  "When the ", HY[1], ", the ", HY[2], " and the ", HY[3], " were followed by the calling rule of the revised procedure (moderated t-test, FDR < 0.05 and an effect of at least 20%), ",
  "their empirical FDRs were ", fdrf(g("ctrl_median_mt", "fdr_strict")), ", ", fdrf(g("bscore_mt", "fdr_strict")), " and ", fdrf(g("robust_z_mt", "fdr_strict")),
  " and their sensitivities ", f2(g("ctrl_median_mt", "sensitivity")), ", ", f2(g("bscore_mt", "sensitivity")), " and ", f2(g("robust_z_mt", "sensitivity")),
  " (Table 2, Fig 4B). With the same rule, the empirical FDR of the B-score fell from ", f2(g("bscore_classic", "fdr_strict")), " to ", fdrf(g("bscore_mt", "fdr_strict")),
  ", but its sensitivity fell from ", f2(g("bscore_classic", "sensitivity")), " to ", f2(g("bscore_mt", "sensitivity")),
  ", and was only ", f2(g("bscore_mt", "sens_80_100")), " even for inhibitions of 80-100%: because the scores of each plate-run are divided by its own median absolute deviation, ",
  "the spread of a strong inhibitor's B-scores across plate-runs grows with its effect, which weakens a replicate-level test on that scale",
  "; the robust z-score, which leaves the positional gradient in place, gave many false calls even with the replicate-level test. ")
mf <- function(m) paste0(f2(g(m, "sens_matched_fdr05")))
cls_best <- best_other$method
p_match <- paste0(
  "At a matched empirical FDR of 5% (Fig 4C), the sensitivity was ", mf("revised"), " for the revised procedure (", mf("revised_noWC"),
  " without the well-position correction), ", mf("bscore_classic"), " for the mean classical B-score, ", mf("legacy_both"), " for the scores of our first analysis, ",
  mf("robust_z"), " for the mean robust z-score, ", mf("ctrl_median_mt"), ", ", mf("bscore_mt"), " and ", mf("robust_z_mt"),
  " for the control-median normalization, the B-score and the robust z-score followed by the moderated test, and ", mf("ssmd"), " for SSMD. ",
  "All methods ranked true hits well over the whole list (mean AUROC ", f2(min(sm$auroc[sm$method %in% c("revised", OTH)]), 3), "-",
  f2(max(sm$auroc[sm$method %in% c("revised", OTH)]), 3), "), and at the top of the list, where calls are made, ",
  if (gap <= 0) paste0(LAB[cls_best], " ranked them at least as well as the revised procedure. ")
  else if (gap < 0.02) paste0(LAB[cls_best], " ranked them almost as well as the revised procedure. ")
  else paste0("the revised procedure ranked them better than the best alternative (", LAB[cls_best], ", ", f2(best_other$sens_matched_fdr05), "). "),
  "The large differences between the methods at their own rules are therefore differences of calling rule: a fixed cut-off of |B| ≥ 3 is not calibrated to a design with three plate-runs, ",
  "the rule of our first analysis controlled the FDR but was insensitive, and the replicate-level test with an effect threshold reached a low FDR without knowledge of the truth. ",
  "Applied to the real screen, the control-median and B-score versions with the moderated test called ", rcall("ctrl_median_mt"), " and ", rcall("bscore_mt"), " units (",
  rcall("ctrl_median_mt", "shared_with_revised"), " and ", rcall("bscore_mt", "shared_with_revised"), " of them among the 26 candidate hits), and the robust z-score version ",
  rcall("robust_z_mt"), ", ", round(100 * rcall("robust_z_mt", "edge_fraction")), "% of them at edge positions (Table 2).")
J$SIM_PARAGRAPH <- paste0(p_own, "\n\n", hy_txt, p_match)
J$SIM_REV_SENS <- f2(g("revised", "sensitivity")); J$SIM_REV_FDR <- fdrf(g("revised", "fdr_strict"))
J$SIM_LEG_SENS <- f2(g("legacy_both", "sensitivity")); J$SIM_LEG_FDR <- fdrq(g("legacy_both", "fdr_strict"))

## abstract, discussion and response sentences
J$ABS_SIM <- paste0("In simulations the procedure detected ", round(100 * g("revised", "sensitivity")), "% of inhibitions of at least 20% at an empirical FDR of ",
  fdrf(g("revised", "fdr_strict")),
  if (gap <= 0) "; at matched FDR the B-score ranked inhibitors at least as well, so the gain is a calibrated calling rule."
  else if (gap < 0.02) "; at matched FDR the B-score ranked inhibitors almost as well, so the gain is mainly a calibrated calling rule."
  else "; it also ranked inhibitors better than the alternatives at matched FDR.")
J$DISC_SIM <- paste0(
  "Compared on equal terms, the methods differed mainly in their calling rules. At a matched FDR of 5% in the simulation, the mean classical B-score ranked true inhibitors ",
  if (gap <= 0) "at least as well as" else "almost as well as", " the revised procedure (sensitivity ", mf("bscore_classic"), " against ", mf("revised"),
  "), and even the scores of our first analysis ranked them well (", mf("legacy_both"), "). What the B-score lacks in this design is a calibrated cut-off (|B| ≥ 3 gave an FDR of ",
  f2(g("bscore_classic", "fdr_strict")), "), and what our first analysis lacked was sensitivity at its own rule. Passing the B-score or the robust z-score through the moderated test did not reproduce the revised procedure (sensitivity at matched FDR ",
  mf("bscore_mt"), " and ", mf("robust_z_mt"), "), and in the real screen the robust z-score version called mostly edge wells. ",
  "The contribution of the revised procedure is therefore a calling rule whose error rate can be checked on mock compounds and in simulation, rather than a better ranking statistic.")
J$RESP_EQUAL <- paste0(
  "- *Same calling rule.* ", hy_txt,
  "In the real screen, these versions called ", rcall("ctrl_median_mt"), " (control median), ", rcall("bscore_mt"), " (B-score) and ", rcall("robust_z_mt"),
  " (robust z-score) units; ", rcall("ctrl_median_mt", "shared_with_revised"), ", ", rcall("bscore_mt", "shared_with_revised"), " and ", rcall("robust_z_mt", "shared_with_revised"),
  " of them are among the 26 candidate hits, and ", round(100 * rcall("robust_z_mt", "edge_fraction")), "% of the robust z-score calls are at edge positions.\n",
  "- *Matched FDR.* ", p_match, "\n",
  "- *Equal numbers of calls.* When every method called, in each simulated screen, the same number of units as the revised procedure, the sensitivity was ",
  f2(g("revised", "sens_at_revised_k")), " for the revised procedure, ", f2(g("bscore_classic", "sens_at_revised_k")), " for the mean classical B-score, ",
  f2(g("legacy_both", "sens_at_revised_k")), " for the scores of our first analysis, and ", f2(g("bscore_mt", "sens_at_revised_k")), " and ",
  f2(g("robust_z_mt", "sens_at_revised_k")), " for the B-score and the robust z-score with the moderated test (S8 Table).\n\n",
  "You were therefore right that the difference lies in the cut-off. We now say so in Results, Discussion and the abstract: the revised procedure does not rank hits better than the mean B-score; ",
  "its contribution is a calling rule whose false-call rate is low in this design and can be checked against mock compounds, which a fixed |B| ≥ 3 cut-off does not provide.")
J$RESP_SIMCAL <- paste0("the proportion of simulated mock compounds with P < 0.05 was ", sprintf("%.1f%%", 100 * median(mp$mock_p05)),
  " (median over ", format(n_it, big.mark = ","), " screens), against 8.2% in the real screen, so the baseline scenario is harder than the real data, as you note.")

## ---- scenario grid -----------------------------------------------------------------
fg <- file.path(OUT, "data/simulation_grid.rds")
if (file.exists(fg)) {
  gr <- readRDS(fg)
  gs <- summarise_sims(gr)
  write.csv(gs %>% mutate(across(where(is.numeric), ~ round(.x, 6))), file.path(TAB, "simulation_grid_summary.csv"), row.names = FALSE)
  G <- function(sc, m, v) gs[[v]][gs$scenario == sc & gs$method == m]
  rv <- gs %>% filter(method == "revised")
  SC <- unique(gs$scenario)
  # ranking of methods at matched FDR in every scenario
  rk <- gs %>% filter(method %in% c("revised", OTH)) %>% group_by(scenario) %>%
    mutate(rank = rank(-sens_matched_fdr05, ties.method = "min")) %>% ungroup()
  rev_rank <- rk %>% filter(method == "revised")
  near_best <- gs %>% filter(method %in% c("revised", OTH)) %>% group_by(scenario) %>%
    summarise(best = max(sens_matched_fdr05), rev = sens_matched_fdr05[method == "revised"], .groups = "drop") %>%
    mutate(gap = best - rev)
  mock_rng <- range(rv$mock_p05)
  closest <- rv$scenario[which.min(abs(rv$mock_p05 - 0.082))]
  gv <- function(sc, v = "fdr_strict", m = "revised") G(sc, m, v)
  big_off <- c("offsets x1.5", "offsets x2")
  hr <- c("hit rate 0.5%", "hit rate 1.7%", "hit rate 3%", "hit rate 6%")
  bsc <- gs %>% filter(method == "bscore_classic")
  ms_best <- gs %>% filter(method %in% c("revised", OTH)) %>% group_by(scenario) %>% slice_max(sens_matched_fdr05, n = 1, with_ties = FALSE) %>% ungroup()
  n_bs_best <- sum(ms_best$method == "bscore_classic")
  J$SIM_GRID_PARAGRAPH <- paste0(
    "Across the 14 scenarios (100 simulated screens each; S14 Fig, S8 Table), the empirical FDR of the revised procedure at its own rule was at most ",
    fdrf(max(rv$fdr_strict[!rv$scenario %in% big_off])), " except when the layout-specific offsets were enlarged: with offsets multiplied by 1.5 and 2 it rose to ",
    fdrf(gv("offsets x1.5")), " and ", fdrf(gv("offsets x2")), ", and ", sprintf("%.1f%%", 100 * gv("offsets x1.5", "mock_p05")), " and ",
    sprintf("%.1f%%", 100 * gv("offsets x2", "mock_p05")), " of the mock compounds had P < 0.05, against 8.2% in the real screen and ",
    sprintf("%.1f%%", 100 * gv("baseline", "mock_p05")), " in the baseline scenario. ",
    "The real-screen value lies between those of the scenarios with offsets halved (", sprintf("%.1f%%", 100 * gv("offsets x0.5", "mock_p05")),
    ") and unchanged, in which the FDR was ", fdrq(gv("offsets x0.5")), " and ", fdrf(gv("baseline")), ". ",
    "Under the two departures from the assumptions of the correction the FDR was ", fdrf(gv("non-additive edge effect")), " (non-additive edge effect) and ",
    fdrf(gv("well bias permuted x2")), " (well-position bias permuted and doubled); without the well-position correction it was ",
    fdrf(gv("well bias permuted x2", m = "revised_noWC")), " under the permuted bias. ",
    "Sensitivity depended mostly on the number of plate-runs (", f2(gv("2 runs per layout", "sensitivity")), ", ", f2(gv("baseline", "sensitivity")), ", ",
    f2(gv("4 runs per layout", "sensitivity")), " and ", f2(gv("6 runs per layout", "sensitivity")), " with two, three, four and six plate-runs per layout) and less on the hit rate (",
    f2(min(sapply(hr, gv, v = "sensitivity"))), "-", f2(max(sapply(hr, gv, v = "sensitivity"))), " for hit rates of 0.5-6%; ",
    f2(gv("hit rate 1.7%", "sensitivity")), " at an FDR of ", fdrf(gv("hit rate 1.7%")), " with the 1.7% call rate of the real screen). ",
    "The rule of our first analysis controlled the FDR in every scenario (at most ", fdrf(max(gs$fdr_strict[gs$method == "legacy_both"])),
    ") with sensitivities of ", f2(min(gs$sensitivity[gs$method == "legacy_both"])), "-", f2(max(gs$sensitivity[gs$method == "legacy_both"])),
    ", and the classical B-score with |B| ≥ 3 had FDRs of ", f2(min(bsc$fdr_strict)), "-", f2(max(bsc$fdr_strict)), ". ",
    "At a matched FDR of 5%, the mean classical B-score ranked true inhibitors best in ", n_bs_best, " of the 14 scenarios, and the revised procedure was within 0.02 of the best method in ",
    sum(near_best$gap <= 0.02), " and within 0.06 in ", sum(near_best$gap <= 0.06), ".")
  la <- read.csv(file.path(TAB, "r2_A_leave_one_out_null.csv"))
  J$DISC_GRID <- paste0(
    "The simulation shares the additive structure that the revised correction assumes. The FDR stayed low under a non-additive edge effect and a well-position bias that does not match the one estimated from the data, ",
    "but rose to ", f2(gv("offsets x2")), " when the layout-specific offsets were doubled. The effect threshold protects against such offsets only if it exceeds the spread of the mock-compound means, ",
    "which should therefore be checked in each screen (here 99% of them deviated from 1 by less than ", f2(la$mock_absdev_p99[1]), ", or ", f2(la$mock_absdev_p99[2]),
    " with the leave-one-out correction). With two plate-runs per layout the sensitivity fell to ", f2(gv("2 runs per layout", "sensitivity")),
    ". A real screen may also contain structures that none of these scenarios represents.")
  sc_lines <- rv %>% mutate(txt = sprintf("%s: sensitivity %s, FDR %s, mock compounds with P < 0.05 %s; first analysis %s/%s; classical B-score %s/%s; B-score with the moderated test %s/%s",
                                           scenario, f2(sensitivity), sapply(fdr_strict, fdrf), sprintf("%.1f%%", 100 * mock_p05),
                                           sapply(scenario, function(s) f2(G(s, "legacy_both", "sensitivity"))), sapply(scenario, function(s) fdrf(G(s, "legacy_both", "fdr_strict"))),
                                           sapply(scenario, function(s) f2(G(s, "bscore_classic", "sensitivity"))), sapply(scenario, function(s) fdrf(G(s, "bscore_classic", "fdr_strict"))),
                                           sapply(scenario, function(s) f2(G(s, "bscore_mt", "sensitivity"))), sapply(scenario, function(s) fdrf(G(s, "bscore_mt", "fdr_strict")))))
  ord <- c("baseline", hr, "offsets x0", "offsets x0.5", big_off, "2 runs per layout", "4 runs per layout", "6 runs per layout", "non-additive edge effect", "well bias permuted x2")
  sc_lines <- sc_lines[match(ord, sc_lines$scenario), ]
  J$RESP_GRID <- paste0(J$SIM_GRID_PARAGRAPH, "\n\nPer scenario (revised procedure; then sensitivity/FDR of the comparators at their own rules):\n\n",
                        paste0("- ", sc_lines$txt, collapse = "\n"), "\n\n", J$DISC_GRID)
  J$RESP_SIMCAL <- paste0("the proportion of simulated mock compounds with P < 0.05 was ", sprintf("%.1f%%", 100 * median(mp$mock_p05)),
    " (median over ", format(n_it, big.mark = ","), " screens), against 8.2% in the real screen, so the baseline scenario is harder than the real data, as you note. ",
    "The real value lies between the scenarios with layout offsets halved (", sprintf("%.1f%%", 100 * gv("offsets x0.5", "mock_p05")), ") and unchanged (",
    sprintf("%.1f%%", 100 * gv("baseline", "mock_p05")), "), in which the revised procedure had sensitivities of ", f2(gv("offsets x0.5", "sensitivity")), " and ",
    f2(gv("baseline", "sensitivity")), " at FDRs of ", fdrf(gv("offsets x0.5")), " and ", fdrf(gv("baseline")), ".")
}

## ---- spike-in -------------------------------------------------------------------
fs <- file.path(OUT, "data/spikein_results.rds")
if (file.exists(fs) && "ctrl_median_mt" %in% unique(readRDS(fs)$method)) {   # spike-ins with the hybrid methods (R2)
  sp <- readRDS(fs)
  a40 <- sp %>% filter(stat == "auc60", type == "amplitude", I60 >= 0.4) %>% group_by(method) %>%
    summarise(s = mean(called, na.rm = TRUE), n = n(), .groups = "drop")
  bg <- sp %>% filter(stat == "auc60") %>% group_by(method, type, iter) %>% summarise(bg = n_bg_called[1], .groups = "drop") %>%
    group_by(method) %>% summarise(bg = mean(bg), .groups = "drop")
  J$spk_sens40 <- as.list(setNames(f2(a40$s), a40$method))
  a24 <- sp %>% filter(stat == "auc60", type == "amplitude", I60 >= 0.2, I60 < 0.4) %>% group_by(method) %>%
    summarise(s = mean(called, na.rm = TRUE), .groups = "drop")
  J$spk_sens2040 <- as.list(setNames(f2(a24$s), a24$method))
  J$spk_bg <- as.list(setNames(f2(bg$bg, 1), bg$method))
  J$SPK_AMP40 <- f2(a40$s[a40$method == "revised"])
  it_lvl <- sp %>% group_by(type, iter, stat, method) %>%
    summarise(auroc = auroc[1], sens = mean(called, na.rm = TRUE), bg = n_bg_called[1], .groups = "drop")
  s1 <- it_lvl %>% group_by(type, stat, method) %>%
    summarise(auroc_sd = sd(auroc), auroc = mean(auroc), sensitivity = mean(sens), bg_calls = mean(bg), .groups = "drop")
  write.csv(s1 %>% mutate(across(where(is.numeric), ~ round(.x, 4))), file.path(TAB, "spikein_summary.csv"), row.names = FALSE)
  st <- sp %>% filter(stat == "auc60", method == "revised") %>%
    mutate(bin = cut(I60, c(-Inf, 0.2, 0.4, Inf), labels = c("lt20", "20_40", "ge40"))) %>%
    group_by(type, bin) %>% summarise(s = mean(called, na.rm = TRUE), n = n(), .groups = "drop")
  sv <- function(t, b) f2(st$s[st$type == t & st$bin == b])
  au <- sp %>% filter(method == "revised_FDR") %>% group_by(type, stat, iter) %>% summarise(a = auroc[1], .groups = "drop") %>%
    group_by(type, stat) %>% summarise(a = mean(a), .groups = "drop")
  av <- function(t, s) f2(au$a[au$type == t & au$stat == s], 3)
  lagd <- sp %>% filter(stat == "auc60", method == "revised", type == "lag") %>% mutate(D = par) %>%
    mutate(db = cut(D, c(0, 10, 20, 30, 40))) %>% group_by(db) %>% summarise(s = mean(called, na.rm = TRUE), .groups = "drop")
  bg_rev <- bg$bg[bg$method == "revised"]
  sb <- J$spk_bg; s24 <- J$spk_sens2040
  J$SPK_PARAGRAPH <- paste0(
    "In the spike-ins (Fig 5, S6 Fig, S9 Table), the revised procedure detected amplitude effects that reduced the AUC over 0-60 hours by at least 40% with a sensitivity of ",
    sv("amplitude", "ge40"), ". ",
    "Lag extensions and rate reductions were detected as reductions of the AUC to the extent that they reduced growth within the 60-hour window: for realized reductions of at least 40%, sensitivity was ",
    sv("lag", "ge40"), " for lag and ", sv("rate", "ge40"), " for rate effects; lags shorter than 10 hours were detected in ", pctx(lagd$s[1]), " of cases and lags of 30-40 hours in ",
    pctx(lagd$s[4]), ". Among un-spiked background units, the revised procedure made ", f2(bg_rev, 1), " calls per iteration on average (",
    sb[["revised_noWC"]], " without the well-position correction), against ",
    sb[["bscore_classic"]], " for the classical B-score, ", sb[["ssmd"]], " for SSMD and ", sb[["preliminary"]], " for the single-reference-well analysis, and ",
    sb[["ctrl_median_mt"]], ", ", sb[["bscore_mt"]], " and ", sb[["robust_z_mt"]], " for the control-median normalization, the B-score and the robust z-score with the test and threshold of the revised procedure (Table 2). ",
    "For amplitude reductions of 20-40%, the sensitivity was ", s24[["revised"]], " for the revised procedure, ",
    s24[["ctrl_median_mt"]], ", ", s24[["bscore_mt"]], " and ", s24[["robust_z_mt"]], " for these three versions, ",
    s24[["robust_z"]], " for the plate robust z-score with |z| ≥ 3 and ", s24[["legacy_both"]],
    " for the ANOVA and mixed-model rule of our first analysis. ",
    "Comparing per-well statistics under the same normalization and test (Fig 5B), the empirical AUC over 0-60 hours and the area under the fitted logistic curve discriminated amplitude spikes equally well (AUROC ",
    av("amplitude", "auc60"), " and ", av("amplitude", "auc_l"), "), slightly better than the logistic carrying capacity k (", av("amplitude", "k"), "), and marginally below the OD~600~ at 60 hours and the AUC over 0-100 hours (", av("amplitude", "od60"), " and ", av("amplitude", "auc100"), "). ",
    "For lag spikes, the time to reach a baseline-subtracted OD~600~ of 0.1 (", av("lag", "t_thr"), ") and the AUC over 0-60 hours (", av("lag", "auc60"), ") performed best, whereas the AUC over 0-100 hours (",
    av("lag", "auc100"), ") lost discrimination because delayed cultures caught up. For rate spikes the maximum growth rate reached ", av("rate", "mu_max"),
    " and the AUC over 0-60 hours ", av("rate", "auc60"), ". No single kinetic parameter was best for every type of effect, whereas the integrated statistics were among the best for all three.")
  J$SPK_AUCL_SENTENCE <- paste0("AUROC ", av("amplitude", "auc_l"), " for the logistic AUC versus ", av("amplitude", "auc60"), " for the empirical AUC for amplitude effects, ",
                                av("lag", "auc_l"), " versus ", av("lag", "auc60"), " for lag and ", av("rate", "auc_l"), " versus ", av("rate", "auc60"), " for rate effects")
}

## ---- Bayesian model ----------------------------------------------------------------
fb <- file.path(TAB, "bayes_full_convergence.csv")
if (file.exists(fb)) {
  cv <- read.csv(fb); bt <- read.csv(file.path(TAB, "bayes_full_units.csv"))
  cmp <- bt %>% filter(unit_type == "compound")
  bo <- cmp %>% filter(bayes_call, !call) %>% arrange(mean_rel)
  fo <- cmp %>% filter(!bayes_call, call)
  sn <- function(x) sub("^1,8-dihydroxyanthraquinone$", "danthron", tolower(sub(" (hydrochloride|nitrate)$", "", x)))
  nrh <- if ("n_rhat_gt_1.01" %in% names(cv)) cv$n_rhat_gt_1.01 else NA
  conv_txt <- paste0("For the ", cv$n_decision_units, " library units with a posterior probability of inhibition above 0.5, which determine the calls, R-hat was at most ",
                     f2(cv$decision_max_rhat, 3), " and the effective sample sizes were at least ", round(min(cv$decision_min_ess_bulk, cv$decision_min_ess_tail)),
                     "; over all parameters, ", nrh, " of ", format(cv$parameters, big.mark = ","), " had R-hat above 1.01 (maximum ", f2(cv$max_rhat, 3),
                     "; minimum bulk and tail effective sample sizes ", round(cv$min_ess_bulk), " and ", round(cv$min_ess_tail), "), and there were ",
                     if (cv$divergent == 0) "no" else cv$divergent, " divergent transitions in ", format(cv$draws, big.mark = ","), " post-warm-up draws")
  J$BAYES_SENTENCE <- paste0("called ", cv$bayes_calls, " library units, ", cv$both, " of them among the ", cv$freq_calls, " frequentist hits; ",
    if (nrow(bo)) paste0(paste(sn(bo$compound), collapse = " and "), " were called only by the Bayesian model (FDR ", paste(f2(bo$fdr), collapse = " and "), ")") else "",
    if (nrow(fo)) paste0(" and ", paste(sn(fo$compound), collapse = " and "), " only by the frequentist analysis (posterior probability ", paste(f2(fo$p_inhib20), collapse = ", "), ")") else "",
    "; none of the 304 mock compounds was called (maximum posterior probability ", f2(cv$mock_max_p_inhib20), "; S8 Fig, S11 Table). ", conv_txt, ".")
}
writeLines(toJSON(J, auto_unbox = TRUE, pretty = TRUE), file.path(BUILD, "extra_numbers.json"))
cat("written", length(J), "entries\n")
for (k in c("SIM_PARAGRAPH", "ABS_SIM", "DISC_SIM", "SIM_GRID_PARAGRAPH", "RESP_EQUAL", "SPK_PARAGRAPH", "BAYES_SENTENCE"))
  if (!is.null(J[[k]])) cat("\n==", k, "==\n", J[[k]], "\n")
