## =============================================================================
## 14_real_calls_by_method.R  -  number of calls of every hit-calling method on the
## real screen (all 60 plate-runs), and overlap with the revised calls
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
src <- readLines("Continuacion_2026/Revision_PLOSONE/R/06_simulation.R")
a <- grep("^run_methods <- function", src); b <- grep("^score_methods <- function", src) - 1
eval(parse(text = src[a:b]))
ws <- readRDS(file.path(OUT, "data/well_summary.rds")) %>% filter(run_id != "L01_r5") %>%
  mutate(unit = ifelse(is_control, sprintf("L%02d_ctrl_%s%02d", layout, row, col), sprintf("L%02d_%s", layout, position)),
         unit_type = ifelse(is_control, "mock", "compound")) %>% arrange(run_id, well_idx)
res <- run_methods(ws %>% select(layout, rep_num, run_id, well_idx, row, col, is_control, auc60, unit, unit_type), do_legacy = TRUE)
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
rev_hits <- prim$unit[prim$unit_type == "compound" & prim$call]
refs <- readRDS(file.path(OUT, "data/reference_sets.rds"))
nm <- prim %>% select(unit, compound)
tab <- bind_rows(lapply(names(res), function(m) {
  d <- res[[m]] %>% left_join(nm, by = "unit"); h <- d$unit[d$call %in% TRUE]
  data.frame(method = m, calls = length(h), shared_with_revised = length(intersect(h, rev_hits)),
             reference_compounds_called = sum(d$compound[d$call %in% TRUE] %in% c(refs$R1, refs$R2)),
             edge_fraction = mean(sub("^L\\d+_\\d\\d([A-H])(\\d\\d)$", "\\1", h) %in% c("A", "H") |
                                    as.integer(sub("^L\\d+_\\d\\d[A-H](\\d\\d)$", "\\1", h)) %in% c(2, 11)))
}))
print(tab)
write.csv(tab, file.path(TAB, "real_calls_by_method.csv"), row.names = FALSE)
