## =============================================================================
## 00_build_dataset.R  -  PLOS ONE revision (PONE-D-26-39244)
## Builds a single tidy well-level dataset from ALL recorded plate-runs (61),
## flags the 57 runs used in the submitted analysis, and checks that the 57
## pipeline CSVs (Placas_wd/) are numerically identical to the laboratory xlsx.
## Run from the project root:
##   Rscript Continuacion_2026/Revision_PLOSONE/R/00_build_dataset.R
## Author: Marcos Parras-Molto
## =============================================================================
suppressMessages({library(readxl); library(dplyr); library(tidyr)})
OUT <- "Continuacion_2026/Revision_PLOSONE"

## ---- compound map ------------------------------------------------------------
lib <- suppressMessages(read_excel(list.files("Placas", pattern = "^Listado", full.names = TRUE)[1]))
names(lib) <- c("position", "rep1", "rep2", "rep3", "compound")
lib$layout   <- as.integer(sub("^(\\d+)\\..*", "\\1", lib$rep1))
lib$well_idx <- as.integer(sub(".*\\.(\\d+)$", "\\1", lib$rep1))
lib <- lib %>% select(layout, well_idx, position, compound) %>% distinct()
stopifnot(nrow(lib) == 19 * 96)

## ---- raw files -----------------------------------------------------------------
xl <- list.files("Placas", pattern = "^placa \\d+ rep ?\\d+\\.xlsx$")
meta <- data.frame(xlsx = xl) %>%
  mutate(layout  = as.integer(sub("^placa (\\d+) .*", "\\1", xlsx)),
         rep_num = as.integer(sub(".*rep ?(\\d+)\\.xlsx$", "\\1", xlsx)),
         run_id  = sprintf("L%02d_r%d", layout, rep_num))
used <- list.files("Placas_wd", pattern = "\\.csv$")
used_key <- sprintf("L%02d_r%d", as.integer(sub("placa_(\\d+)_.*", "\\1", used)),
                    as.integer(sub(".*rep_?(\\d+)\\.csv$", "\\1", used)))
meta$used_original <- meta$run_id %in% used_key
meta$csv <- used[match(meta$run_id, used_key)]
cat(sprintf("Recorded plate-runs: %d | used in submitted analysis: %d\n",
            nrow(meta), sum(meta$used_original)))

read_run <- function(i) {
  x <- suppressMessages(read_excel(file.path("Placas", meta$xlsx[i]),
                                   col_names = FALSE, .name_repair = "minimal"))
  hdr <- as.character(unlist(x[1, ])); x <- x[-1, ]
  x <- as.data.frame(lapply(x, function(v) as.numeric(as.character(v))))
  names(x) <- hdr
  names(x)[1] <- "time_h"
  x <- x[!is.na(x$time_h), ]
  long <- pivot_longer(x, -time_h, names_to = "well_id", values_to = "od")
  long$well_idx   <- as.integer(sub(".*\\.(\\d+)$", "\\1", long$well_id))
  long$rep_letter <- sub("^\\d+\\.([A-Z])\\..*$", "\\1", long$well_id)
  long$layout  <- meta$layout[i]; long$rep_num <- meta$rep_num[i]
  long$run_id  <- meta$run_id[i]; long$used_original <- meta$used_original[i]
  long
}
dat <- bind_rows(lapply(seq_len(nrow(meta)), read_run))

## ---- integrity check: xlsx vs pipeline csv ------------------------------------
maxdiff <- sapply(which(meta$used_original), function(i) {
  cs <- read.csv(file.path("Placas_wd", meta$csv[i]), check.names = FALSE)
  xr <- dat[dat$run_id == meta$run_id[i], ]
  m  <- as.matrix(cs[, -1])
  xw <- pivot_wider(xr[, c("time_h", "well_id", "od")], names_from = well_id, values_from = od)
  xw <- as.matrix(xw[, colnames(m)])
  c(od = max(abs(xw - m)), time = max(abs(as.numeric(cs[, 1]) - sort(unique(xr$time_h)))),
    nt = nrow(cs))
})
cat(sprintf("Max |xlsx - csv| over 57 runs: OD = %.3g ; time = %.3g ; time points = %s\n",
            max(maxdiff["od", ]), max(maxdiff["time", ]),
            paste(unique(maxdiff["nt", ]), collapse = ",")))

## ---- annotate -----------------------------------------------------------------
dat <- dat %>%
  mutate(row = LETTERS[ceiling(well_idx / 12)],
         col = ((well_idx - 1) %% 12) + 1,
         is_control = col %in% c(1, 12)) %>%
  left_join(lib, by = c("layout", "well_idx"))
cat("Control-column wells whose library entry is not CONTROL:",
    sum(dat$compound[dat$is_control] != "CONTROL", na.rm = TRUE), "\n")
dat$compound[dat$is_control] <- "CONTROL"

## ---- library accounting --------------------------------------------------------
cmp <- lib %>% filter(!(((well_idx - 1) %% 12 + 1) %in% c(1, 12)))
acc <- cmp %>% group_by(layout) %>%
  summarise(wells = n(),
            empty = sum(is.na(compound) | toupper(compound) %in% c("", "EMPTY", "VACIO", "NA")),
            unique_names = n_distinct(compound), .groups = "drop")
print(as.data.frame(acc))
dup <- cmp %>% filter(!is.na(compound)) %>% count(compound) %>% filter(n > 1)
cat(sprintf("Compound wells: %d | unique names: %d | names in >1 well: %d\n",
            nrow(cmp), n_distinct(cmp$compound), nrow(dup)))
print(as.data.frame(cmp %>% filter(compound %in% dup$compound) %>% arrange(compound)))
excl <- cmp %>% filter(layout %in% c(1, 18))
kept <- cmp %>% filter(!layout %in% c(1, 18))
cat(sprintf("Unique names on layouts 1+18: %d ; on retained layouts: %d ; only on 1+18: %d\n",
            n_distinct(excl$compound), n_distinct(kept$compound),
            length(setdiff(unique(excl$compound), unique(kept$compound)))))

saveRDS(dat, file.path(OUT, "data/od_long_all_runs.rds"))
write.csv(meta[, c("run_id", "layout", "rep_num", "xlsx", "csv", "used_original")],
          file.path(OUT, "output/tables/run_inventory.csv"), row.names = FALSE)
write.csv(lib, file.path(OUT, "data/library_map.csv"), row.names = FALSE)
cat("Saved od_long_all_runs.rds (", nrow(dat), "rows )\n")
