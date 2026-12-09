## =============================================================================
## 03_legacy_and_pvalues.R  -  PLOS ONE revision
## (1) Re-implements the submitted inference exactly (B-score on the 8 x 10 compound
##     block, controls uncorrected; per-layout ANOVA of the compound replicates vs the
##     48 pooled controls of the layout; per-compound LMM auc ~ Chemical + (1|layout)
##     on the compound wells plus all library controls; BH; intersection) on the
##     submitted 51-run set and checks it against the submitted output tables.
## (2) Applies the same legacy procedure to the mock compounds (control positions).
## (3) Collects p-values of legacy ANOVA, legacy LMM, revised model (compounds and
##     mock units) for the p-value histograms.
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
inv <- read.csv(file.path(TAB, "run_inventory.csv"))
sel51 <- inv$run_id[inv$used_original & !inv$layout %in% c(1, 18)]
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id %in% sel51)

## submitted AUC used t <= 60 h (dropping the 60.01-h reading in 42 runs); reproduce it
dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds")) %>% filter(run_id %in% sel51)
trap <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
a_sub <- dat %>% arrange(run_id, well_idx, time_h) %>% group_by(run_id, well_idx) %>%
  summarise(auc_sub = trap(time_h[time_h <= 60], pmax(od - od[1], 0)[time_h <= 60]), .groups = "drop")
ws <- ws %>% left_join(a_sub, by = c("run_id", "well_idx"))
## the submitted annotation of layout 10 (Ebselen at well 25 = C1; well 23 = control)
ws$is_ctrl_sub <- ws$is_control
ws$is_ctrl_sub[ws$layout == 10 & ws$well_idx == 23] <- TRUE
ws$is_ctrl_sub[ws$layout == 10 & ws$well_idx == 25] <- FALSE
ws$compound_sub <- ws$compound
ws$compound_sub[ws$layout == 10 & ws$well_idx == 23] <- "CONTROL"
ws$compound_sub[ws$layout == 10 & ws$well_idx == 25] <- "Ebselen"

legacy_from_wells <- function(ws, auc_col, ctrl_col, cmpd_col, unit_fun) {
  ws <- ws %>% arrange(run_id, well_idx)
  cw <- ws %>% group_by(run_id) %>% group_modify(function(d, k) {
    a <- d[[auc_col]]; m <- as_plate(a); blk <- m[, 2:11]
    mp <- medpolish(blk, trace.iter = FALSE, na.rm = TRUE)
    d$auc_b <- from_plate(cbind(NA, blk - outer(mp$row, mp$col, "+"), NA))
    d
  }) %>% ungroup()
  cw$auc_b[cw$col %in% c(1, 12)] <- cw[[auc_col]][cw$col %in% c(1, 12)]  # col-1/12 compounds keep raw value
  cmpd <- cw %>% filter(!.data[[ctrl_col]]) %>% mutate(unit = unit_fun(.))
  ctrl <- cw %>% filter(.data[[ctrl_col]]) %>% transmute(layout, auc = .data[[auc_col]])
  list(cmpd = cmpd, ctrl = ctrl)
}
## submitted pipeline names units by compound name (duplicates pooled, controls of first layout)
L <- legacy_from_wells(ws, "auc_sub", "is_ctrl_sub", "compound_sub",
                       function(d) d$compound_sub)
t0 <- Sys.time()
leg <- legacy_inference(L$cmpd %>% select(unit, layout, auc_b), L$ctrl)
cat(sprintf("legacy inference: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat(sprintf("legacy (re-implemented): units %d | ANOVA FDR<0.05 %d | LMM FDR<0.05 %d | both %d\n",
            nrow(leg), sum(leg$fdr_anova < 0.05), sum(leg$fdr_lmm < 0.05), sum(leg$call_legacy)))
old_a <- read.delim("Continuacion_2026/Revision_metodos/Res_statistics_robusto.txt")
old_l <- read.delim("Continuacion_2026/Revision_metodos/Res_statistics_LMM.txt")
old_a$Chemical <- trimws(old_a$Chemical); old_l$Chemical <- trimws(old_l$Chemical)
both_old <- intersect(old_a$Chemical[old_a$FDR_BH < 0.05], old_l$Chemical[old_l$FDR_BH < 0.05])
cat(sprintf("submitted tables: ANOVA %d | LMM %d | both %d\n", sum(old_a$FDR_BH < 0.05),
            sum(old_l$FDR_BH < 0.05), length(both_old)))
cat("both (submitted) not in re-implementation:", paste(setdiff(both_old, leg$unit[leg$call_legacy]), collapse = "; "), "\n")
cat("both (re-implementation) not in submitted:", paste(setdiff(leg$unit[leg$call_legacy], both_old), collapse = "; "), "\n")
mm <- merge(leg, old_a[, c("Chemical", "ANOVA")], by.x = "unit", by.y = "Chemical")
cat(sprintf("Spearman(log p) re-implemented vs submitted ANOVA: %.4f (n=%d)\n",
            cor(log(mm$p_anova), log(mm$ANOVA), method = "spearman"), nrow(mm)))
write.csv(leg, file.path(TAB, "legacy_reimplementation_51runs.csv"), row.names = FALSE)

## ---- legacy procedure applied to mock compounds -----------------------------------------
## each control position of a layout is treated as a "compound" (3 replicate wells) and
## compared with the remaining control wells of the layout (ANOVA) / library (LMM)
ctrl_w <- ws %>% filter(is_control) %>% mutate(unit = sprintf("L%02d_%s%02d", layout, row, col))
mock_p <- bind_rows(lapply(unique(ctrl_w$unit), function(u) {
  a <- ctrl_w %>% filter(unit == u); Lr <- a$layout[1]
  b <- ctrl_w %>% filter(layout == Lr, unit != u)
  g <- factor(c(rep("k", nrow(a)), rep("c", nrow(b))))
  pa <- anova(lm(c(a$auc_sub, b$auc_sub) ~ g))$`Pr(>F)`[1]
  oth <- ctrl_w %>% filter(unit != u)
  dd <- data.frame(auc = c(a$auc_sub, oth$auc_sub),
                   g = factor(c(rep("k", nrow(a)), rep("c", nrow(oth))), levels = c("c", "k")),
                   layout_f = factor(c(a$layout, oth$layout)))
  fit <- suppressMessages(suppressWarnings(lmerTest::lmer(auc ~ g + (1 | layout_f), data = dd, REML = FALSE)))
  data.frame(unit = u, p_anova = pa, p_lmm = coef(summary(fit))[2, "Pr(>|t|)"])
}))
cat(sprintf("legacy on mock compounds (n=%d): ANOVA p<0.05 %.1f%% | LMM p<0.05 %.1f%%\n",
            nrow(mock_p), 100 * mean(mock_p$p_anova < 0.05), 100 * mean(mock_p$p_lmm < 0.05)))
write.csv(mock_p, file.path(TAB, "legacy_mock_pvalues.csv"), row.names = FALSE)

## ---- revised p-values ----------------------------------------------------------------------
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
pv <- bind_rows(
  data.frame(model = "Legacy per-layout ANOVA", set = "Compounds", p = leg$p_anova),
  data.frame(model = "Legacy per-compound LMM", set = "Compounds", p = leg$p_lmm),
  data.frame(model = "Legacy per-layout ANOVA", set = "Mock compounds (DMSO)", p = mock_p$p_anova),
  data.frame(model = "Legacy per-compound LMM", set = "Mock compounds (DMSO)", p = mock_p$p_lmm),
  data.frame(model = "Revised moderated t", set = "Compounds", p = prim$p[prim$unit_type == "compound"]),
  data.frame(model = "Revised moderated t", set = "Mock compounds (DMSO)", p = prim$p[prim$unit_type == "mock"]))
write.csv(pv, file.path(TAB, "pvalues_all_models.csv"), row.names = FALSE)
print(pv %>% group_by(model, set) %>% summarise(n = n(), p05 = round(100 * mean(p < 0.05), 1),
                                                 p01 = round(100 * mean(p < 0.01), 1), .groups = "drop"))
