## =============================================================================
## 00_from_deposit.R  -  alternative to 00_build_dataset.R that starts from the deposit
## (Zenodo / GitHub / S1 Dataset) instead of the laboratory xlsx files.
## It rebuilds data/od_long_all_runs.rds, data/library_map.csv and output/tables/run_inventory.csv
## exactly as 00_build_dataset.R does, and places the outputs of the first analysis and the
## ChEMBL extract where the later scripts expect them. Then run 01, 02, ... in numerical order.
## Usage, from a working directory that will hold Continuacion_2026/Revision_PLOSONE/:
##   mkdir -p Continuacion_2026/Revision_PLOSONE/R && cp <deposit>/code/revision/* Continuacion_2026/Revision_PLOSONE/R/
##   Rscript Continuacion_2026/Revision_PLOSONE/R/00_from_deposit.R <path to the deposit root>
## =============================================================================
suppressMessages({library(dplyr); library(tidyr)})
OUT <- "Continuacion_2026/Revision_PLOSONE"
args <- commandArgs(trailingOnly = TRUE)
DEP <- if (length(args)) args[1] else file.path(OUT, "deposit")
for (d in c("data/external", "output/tables", "output/figs", "output/si_tables", "manuscript/build"))
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)

fm <- read.csv(file.path(DEP, "raw_OD600/filename_mapping.csv"), stringsAsFactors = FALSE)
pm <- read.csv(file.path(DEP, "design/plate_map.csv"), stringsAsFactors = FALSE)
## library map in the form written by 00_build_dataset.R (controls coded "CONTROL"); the layout-10
## correction is already applied in the deposited plate map and is re-applied, idempotently, by 01
lib <- pm %>% transmute(layout, well_idx = well_index, position = prestwick_position,
                        compound = ifelse(grepl("^CONTROL", compound), "CONTROL", compound))
dat <- bind_rows(lapply(seq_len(nrow(fm)), function(i) {
  x <- read.csv(file.path(DEP, fm$deposited_file[i]), check.names = FALSE)
  names(x)[1] <- "time_h"
  long <- pivot_longer(x, -time_h, names_to = "well_id", values_to = "od")
  long$well_idx <- as.integer(sub(".*\\.(\\d+)$", "\\1", long$well_id))
  long$rep_letter <- sub("^\\d+\\.([A-Z])\\..*$", "\\1", long$well_id)
  long$layout <- fm$layout[i]; long$rep_num <- fm$replicate[i]
  long$run_id <- sprintf("L%02d_r%d", fm$layout[i], fm$replicate[i])
  long$used_original <- as.logical(fm$used_in_first_analysis[i])
  long
}))
dat <- dat %>% mutate(row = LETTERS[ceiling(well_idx / 12)], col = ((well_idx - 1) %% 12) + 1, is_control = col %in% c(1, 12)) %>%
  left_join(lib, by = c("layout", "well_idx"))
dat$compound[dat$is_control] <- "CONTROL"
saveRDS(dat, file.path(OUT, "data/od_long_all_runs.rds"))
write.csv(lib, file.path(OUT, "data/library_map.csv"), row.names = FALSE)
inv <- fm %>% transmute(run_id = sprintf("L%02d_r%d", layout, replicate), layout, rep_num = replicate,
                        xlsx = laboratory_file, csv = ifelse(is.na(pipeline_file_first_analysis) | pipeline_file_first_analysis == "",
                                                             NA, pipeline_file_first_analysis),
                        used_original = as.logical(used_in_first_analysis))
write.csv(inv, file.path(OUT, "output/tables/run_inventory.csv"), row.names = FALSE)
## outputs of the first analysis (used only for the checks in 01 and 03) and the ChEMBL extract (17b, 17c)
fa <- file.path(DEP, "first_analysis_outputs")
if (dir.exists(fa)) {
  dir.create("Continuacion_2026/Revision_metodos", recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(fa, full.names = TRUE), "Continuacion_2026/Revision_metodos", overwrite = TRUE)
}
ex <- file.path(DEP, "external_data")
if (dir.exists(ex)) file.copy(list.files(ex, full.names = TRUE), file.path(OUT, "data/external"), overwrite = TRUE)
cat(sprintf("rebuilt od_long_all_runs.rds from the deposit: %d plate-run files, %s readings\n",
            nrow(fm), format(nrow(dat), big.mark = ",")))
