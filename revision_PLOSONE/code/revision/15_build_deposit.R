## =============================================================================
## 15_build_deposit.R  -  builds the data/code deposit for the new Zenodo version of
## "Prestwick yeast screen: code, data and manuscript" (second revision for PLOS ONE, v1.2.0)
##   raw_OD600/                 60 distinct plate-runs, unmodified readings (CSV)
##   raw_OD600/duplicate_file/  the 180-degree-rotated copy of run 1 of layout 1
##   design/                    plate map with compound names and position codes
##   code/revision/             all scripts of the revised analysis (00-18)
##   code/manuscript_build/     document builder, reference list and markdown sources
##   first_analysis_outputs/    result files of the first analysis (used only for checks)
##   external_data/             ChEMBL extract used for the comparison with published potencies
##   results/                   supporting tables, per-unit results, corrections log, key numbers
##   MANIFEST.md5               md5 checksum of every file
## Supporting tables are written here with the internal numbers of the scripts; the copy that is
## uploaded (assemble_submission.py) renames them to the article numbers.
## =============================================================================
suppressMessages({library(dplyr); library(tidyr)})
OUT <- "Continuacion_2026/Revision_PLOSONE"
DEP <- file.path(OUT, "deposit"); unlink(DEP, recursive = TRUE)
for (d in c("raw_OD600/duplicate_file", "design", "code/revision", "code/manuscript_build", "first_analysis_outputs",
            "external_data", "results"))
  dir.create(file.path(DEP, d), recursive = TRUE)
dat <- readRDS(file.path(OUT, "data/od_long_all_runs.rds"))
inv <- read.csv(file.path(OUT, "output/tables/run_inventory.csv"))
map <- list()
for (r in inv$run_id) {
  d <- dat %>% filter(run_id == r) %>% arrange(well_idx, time_h)
  w <- d %>% select(time_h, well_id, od) %>% pivot_wider(names_from = well_id, values_from = od) %>% rename(hours = time_h)
  w <- w[, c("hours", unique(d$well_id[order(d$well_idx)]))]
  L <- unique(d$layout); k <- unique(d$rep_num)
  if (r == "L01_r5") {
    fn <- "raw_OD600/duplicate_file/plate_01_rep_5_DUPLICATE_rotated_copy_of_rep_1.csv"
  } else fn <- sprintf("raw_OD600/plate_%02d_rep_%d.csv", L, k)
  write.csv(w, file.path(DEP, fn), row.names = FALSE, quote = FALSE)
  map[[r]] <- data.frame(deposited_file = fn, laboratory_file = inv$xlsx[inv$run_id == r],
                         pipeline_file_first_analysis = inv$csv[inv$run_id == r],
                         layout = L, replicate = k, used_in_first_analysis = inv$used_original[inv$run_id == r],
                         used_in_revised_analysis = r != "L01_r5")
}
write.csv(bind_rows(map), file.path(DEP, "raw_OD600/filename_mapping.csv"), row.names = FALSE, na = "")
## design: corrected plate map
lib <- read.csv(file.path(OUT, "data/library_map.csv"))
lib$compound[lib$layout == 10 & lib$well_idx == 23] <- "Ebselen"; lib$position[lib$layout == 10 & lib$well_idx == 23] <- "10B11"
lib$compound[lib$layout == 10 & lib$well_idx == 25] <- "CONTROL"; lib$position[lib$layout == 10 & lib$well_idx == 25] <- "CONTROL"
lib$compound[is.na(lib$compound) | lib$position == "CONTROL"] <- "CONTROL (0.1% DMSO)"
lib <- lib %>% mutate(row = LETTERS[ceiling(well_idx / 12)], column = ((well_idx - 1) %% 12) + 1) %>%
  select(layout, well_index = well_idx, row, column, prestwick_position = position, compound)
write.csv(lib, file.path(DEP, "design/plate_map.csv"), row.names = FALSE)
## code, first-analysis outputs, external data and results
file.copy(list.files(file.path(OUT, "R"), full.names = TRUE), file.path(DEP, "code/revision"))
mb <- file.path(OUT, "manuscript")
file.copy(file.path(mb, c("build_docs.py", "refs.py", "assemble_submission.py", "author_inputs_R2.json",
                          "manuscript_R2.md", "wordcompare.ps1")),
          file.path(DEP, "code/manuscript_build"))
file.copy(file.path("Continuacion_2026/Revision_metodos", c("Res_controles_robusto.txt", "Res_statistics_robusto.txt", "Res_statistics_LMM.txt")),
          file.path(DEP, "first_analysis_outputs"))
file.copy(list.files(file.path(OUT, "data/external"), full.names = TRUE), file.path(DEP, "external_data"))
file.copy(list.files(file.path(OUT, "output/si_tables"), full.names = TRUE), file.path(DEP, "results"))
file.copy(file.path(OUT, "output/key_numbers.txt"), file.path(DEP, "results"))
file.copy(file.path(OUT, "output/tables/corrections_log.csv"), file.path(DEP, "results"))
n_read <- nrow(dat %>% filter(run_id != "L01_r5"))
scripts <- sort(list.files(file.path(OUT, "R")))
writeLines(c(
  "# Prestwick yeast screen - raw data, code and results (version 1.2.0; second revision for PLOS ONE, PONE-D-26-39244)",
  "",
  "This version accompanies the second revision of the article *Calibrating hit calling in 96-well kinetic growth screens:",
  "a re-analysis of a yeast drug-library screen with positional correction and replicate-level inference* (Parras-Moltó and García-Ríos).",
  "Code: https://github.com/mparmol/prestwick-yeast-screen . Licence: data CC BY 4.0; code MIT; the ChEMBL extract in external_data/ is CC BY-SA 3.0 (ChEMBL).",
  "",
  "## raw_OD600/",
  sprintf("Unmodified OD600 readings of the 60 distinct plate-runs of the screen (%s readings; 96 wells x 101 hourly readings, 0-100 h).", format(n_read, big.mark = ",")),
  "One CSV per plate-run: column `hours` (instrument timestamps) followed by 96 well columns named `<layout>.<replicate letter>.<well index>` (well index 1-96 in reading order A1, A2, ..., H12).",
  "Layouts 1, 5 and 18 have four plate-runs; the others three. `filename_mapping.csv` gives the laboratory file of origin, the file used by the first analysis and whether each run was used in the first and in the revised analysis.",
  "`duplicate_file/` holds a laboratory file that contains exactly the readings of plate 1 run 1 rotated by 180 degrees (well j = well 97 - j); it is not an independent run and is not analysed.",
  "Together: 61 files (60 plate-runs and the duplicate).",
  "",
  "## design/plate_map.csv",
  "Layout, well index, row, column, Prestwick position code and compound for every well. Columns 1 and 12 hold the 16 controls (0.1% DMSO). The listing error for layout 10 (ebselen assigned to well C1) is corrected to the position code (B11).",
  "",
  "## code/revision/",
  paste0("Scripts of the revised analysis (R 4.4.3; Python 3.12 for 17a, 17b and the reference checks): ", paste(scripts, collapse = ", "), "."),
  "To reproduce from this deposit: in an empty working directory, copy code/revision/ to Continuacion_2026/Revision_PLOSONE/R/, run",
  "`Rscript Continuacion_2026/Revision_PLOSONE/R/00_from_deposit.R <path of this deposit>` (it replaces 00_build_dataset.R, which reads the laboratory xlsx files),",
  "then 01-05, 06_simulation.R main 1000, 06_simulation.R grid 100, 07_spikein.R 40, 08, 08b, 09, 13, 14, 17_R2_robustness.R, 17c_external_reference.R (17a/17b re-download and match ChEMBL; the extract used is in external_data/), 12, 16, 10, 11, 18 and 15.",
  "`functions.R` holds shared functions and `fig_style.R` the figure style.",
  "",
  "## code/manuscript_build/",
  "`build_docs.py` fills every number of the manuscript from the result tables (no manual transcription), numbers the references and writes the Word files; `refs.py` is the reference list, checked against Crossref with code/revision/check_refs_R2.py.",
  "",
  "## first_analysis_outputs/",
  "Result files of the first analysis (per-well control AUC, per-compound ANOVA and mixed-model statistics), used only to check that the re-implementation in 01 and 03 reproduces them.",
  "",
  "## external_data/",
  "ChEMBL (release 37) activities of S. cerevisiae (target CHEMBL361; MIC, MIC50, MIC80, IC50, IC80, GI50), the molecules, and their match to the library (17a_fetch_chembl.py, 17b_match_chembl.py).",
  "",
  "## results/",
  "Supporting tables S1-S16 of the article (xlsx, article numbering). The scripts write S1-S12 with the internal numbers of the first revision; the archive is assembled with the article numbers (internal -> article: S1->S4, S2->S5, S3->S6, S4->S7, S5->S8, S6->S9, S7->S12, S8->S1, S9->S10, S10->S3, S11->S2, S12->S11; S13-S16 unchanged; manuscript/assemble_submission.py).",
  "`corrections_log.csv`: corrections made to the data and to the first analysis during the re-analysis. `key_numbers.txt`: every number quoted in the article, printed from the analysis outputs.",
  "",
  "## MANIFEST.md5",
  "md5 checksum of every file of this deposit."), file.path(DEP, "README.md"))
fl <- list.files(DEP, recursive = TRUE)
md5 <- tools::md5sum(file.path(DEP, fl))
writeLines(paste(unname(md5), fl, sep = "  "), file.path(DEP, "MANIFEST.md5"))
cat("deposit built:", length(fl) + 1, "files;", sum(grepl("^raw_OD600/.*\\.csv$", fl) & !grepl("mapping", fl)), "raw OD600 files\n")
