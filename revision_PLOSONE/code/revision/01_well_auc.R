## =============================================================================
## 01_well_auc.R  -  PLOS ONE revision
## Well-level summaries from the tidy OD dataset (all 61 recorded plate-runs):
##   * corrects the layout-10 annotation error (Ebselen listed at well 25/C1 but
##     its Prestwick position code is B11 = well 23; well 23 was listed as CONTROL)
##   * AUC on [0, 60 h] of the t0-subtracted, zero-floored trajectory (as submitted)
##   * AUC on [0, 100 h] (full recording) for the lag/recovery analysis
##   * t0 OD600 (optical-interference screen), OD at 60 h and 100 h
## Output: data/well_summary.rds
## =============================================================================
suppressMessages({library(dplyr)})
OUT <- "Continuacion_2026/Revision_PLOSONE"
dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds"))

## ---- layout-10 annotation fix ----------------------------------------------
fix <- dat$layout == 10 & dat$well_idx %in% c(23, 25)
dat$compound[fix & dat$well_idx == 23] <- "Ebselen"
dat$position[fix & dat$well_idx == 23] <- "10B11"
dat$compound[fix & dat$well_idx == 25] <- "CONTROL"
dat$position[fix & dat$well_idx == 25] <- "CONTROL"
dat$is_control <- dat$compound == "CONTROL"
stopifnot(all(dat$is_control == (dat$col %in% c(1, 12))))
dat$compound <- trimws(dat$compound)

trap <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
## readings are hourly with real timestamps (0, 1.01, 2.01, ...); the 60-h window
## keeps every reading with t <= 60.5 h, i.e. 61 readings, exactly as submitted
ws <- dat %>% arrange(run_id, well_idx, time_h) %>%
  group_by(run_id, layout, rep_num, used_original, well_idx, row, col, is_control,
           compound, position) %>%
  summarise(od0      = od[1],
            auc60    = trap(time_h[time_h <= 60.5], pmax(od - od[1], 0)[time_h <= 60.5]),
            auc100   = trap(time_h, pmax(od - od[1], 0)),
            od60     = (od - od[1])[which.min(abs(time_h - 60))],
            od100    = (od - od[1])[length(od)],
            max_t    = max(time_h), n_t = n(), .groups = "drop")
ws$row_i <- match(ws$row, LETTERS)
ws$edge  <- ws$row %in% c("A", "H") | ws$col %in% c(1, 2, 11, 12)
saveRDS(ws, file.path(OUT, "data/well_summary.rds"))
cat(sprintf("wells: %d | runs: %d | readings per well: %s | max time: %.1f h\n",
            nrow(ws), n_distinct(ws$run_id), paste(unique(ws$n_t), collapse = ","),
            max(ws$max_t)))

## ---- reproduce the submitted AUC values (sanity check) ----------------------
old <- read.delim("Continuacion_2026/Revision_metodos/Res_controles_robusto.txt")
old$run_id <- sprintf("L%02d_r%s", old$plate, sub(".*rep_?", "", old$run))
old$well_idx <- as.integer(sub(".*\\.", "", old$Well))
chk <- inner_join(old, ws, by = c("run_id", "well_idx"))
cat(sprintf("control AUC check vs submitted (n=%d): max abs diff = %.2e\n",
            nrow(chk), max(abs(chk$auc - chk$auc60))))
