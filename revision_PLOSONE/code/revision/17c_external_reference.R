## =============================================================================
## 17c_external_reference.R  -  PLOS ONE revision R2
## External yeast data (editor, major comment 6; reviewer 3):
##  (1) library compounds with published growth-inhibition potencies against S. cerevisiae
##      in ChEMBL (17a/17b): recall of compounds reported active at <= 10 uM and AUROC of the
##      screen's inhibition score, independent of the screen and of both analyses
##  (2) reference-set AUROC with known inhibitors removed from the negatives
##  (3) antifungal agents: the screened concentration against the published potencies
## Outputs: output/tables/r2_external_*.csv
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
prim <- readRDS(file.path(OUT, "data/primary_results.rds")) %>% filter(unit_type == "compound")
refs <- readRDS(file.path(OUT, "data/reference_sets.rds"))
leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
core18 <- setdiff(leg$unit[leg$call_legacy], c("Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid"))
ext <- read.csv(file.path(OUT, "data/external/prestwick_chembl_summary.csv"), stringsAsFactors = FALSE)
lib <- read.csv(file.path(OUT, "data/library_map.csv"))
mw <- read.csv(file.path(OUT, "data/external/chembl_scerevisiae_molecules.csv"), stringsAsFactors = FALSE)
by_name <- prim %>% group_by(compound) %>%
  summarise(mean_rel = min(mean_rel), fdr = min(fdr), called = any(call), layouts = paste(layout, collapse = "/"), .groups = "drop") %>%
  mutate(inhib = 1 - mean_rel, R1 = compound %in% refs$R1, R2 = compound %in% refs$R2, first_analysis_hit = compound %in% core18)
d <- ext %>% filter(class != "no_data") %>% left_join(by_name, by = "compound")
stopifnot(all(!is.na(d$mean_rel)))
au <- function(lab, score) as.numeric(pROC::auc(pROC::roc(lab, score, quiet = TRUE, direction = "<")))
pos <- d$class == "active_le10"
s1 <- data.frame(
  set = c("ChEMBL: median reported potency <= 10 uM", "ChEMBL: median reported potency > 10 uM"),
  n = c(sum(pos), sum(!pos)), called = c(sum(d$called[pos]), sum(d$called[!pos])),
  first_analysis_hits = c(sum(d$first_analysis_hit[pos]), sum(d$first_analysis_hit[!pos])),
  in_R1_or_R2 = c(sum((d$R1 | d$R2)[pos]), sum((d$R1 | d$R2)[!pos])),
  median_AUC_rel = c(median(d$mean_rel[pos]), median(d$mean_rel[!pos])))
s1$auroc_active_vs_inactive <- au(pos, d$inhib)
s1$auroc_95ci <- paste(sprintf("%.2f", as.numeric(pROC::ci.auc(pROC::roc(pos, d$inhib, quiet = TRUE, direction = "<")))[c(1, 3)]), collapse = "-")
print(s1)
print(d %>% arrange(median_uM) %>% select(compound, median_uM, n_records, n_documents, class, mean_rel, fdr, called, R1, R2) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())
write.csv(d %>% arrange(class, median_uM) %>% select(compound, layouts, chembl_parent, n_records, n_documents, types, median_uM, min_uM, max_uM, class,
                                                     mean_rel, fdr, called, R1, R2, first_analysis_hit) %>%
            mutate(across(where(is.numeric), ~ signif(.x, 4))), file.path(TAB, "r2_external_chembl_compounds.csv"), row.names = FALSE)
write.csv(s1 %>% mutate(across(where(is.numeric), ~ round(.x, 3))), file.path(TAB, "r2_external_chembl_summary.csv"), row.names = FALSE)

## (2) reference-set AUROC: all other library compounds as negatives, then with compounds that are
## known yeast growth inhibitors removed from the negatives (ChEMBL actives at <= 10 uM and the
## four named by the editor: cycloheximide, doxorubicin, methotrexate, amiodarone)
named <- c("Cycloheximide", "Doxorubicin hydrochloride", "Methotrexate", "Amethopterin (R,S)", "Amiodarone hydrochloride")
known <- union(d$compound[pos], named)
refpos <- by_name$R1 | by_name$R2
neg_all <- !refpos; neg_clean <- !refpos & !by_name$compound %in% known
s2 <- data.frame(negatives = c("All other library compounds", "Other library compounds, known inhibitors removed"),
                 n_reference = sum(refpos), n_negatives = c(sum(neg_all), sum(neg_clean)),
                 auroc = c(au(refpos[refpos | neg_all], by_name$inhib[refpos | neg_all]),
                           au(refpos[refpos | neg_clean], by_name$inhib[refpos | neg_clean])),
                 removed = c("", paste(intersect(known, by_name$compound[neg_all]), collapse = "; ")))
## the same comparison with the per-unit statistic of the first revision (-log10 moderated P, AUROC 0.78)
ul <- prim %>% mutate(lab = compound %in% c(refs$R1, refs$R2), known = compound %in% known)
s2$auroc_unit_level_log10p <- c(au(ul$lab, -log10(ul$p)), au(ul$lab[ul$lab | !ul$known], -log10(ul$p[ul$lab | !ul$known])))
print(s2)
write.csv(s2 %>% mutate(across(starts_with("auroc"), ~ round(.x, 3))), file.path(TAB, "r2_external_reference_auroc.csv"), row.names = FALSE)

## (3) antifungal agents: screened concentration (10 uM, in ug/mL) against published potencies
mwt <- mw %>% filter(parent_chembl_id == molecule_chembl_id | TRUE) %>% select(parent_chembl_id, full_mwt) %>%
  mutate(full_mwt = suppressWarnings(as.numeric(full_mwt))) %>% filter(!is.na(full_mwt)) %>% group_by(parent_chembl_id) %>%
  summarise(mwt_parent = min(full_mwt), .groups = "drop")
af <- by_name %>% filter(R1) %>% left_join(ext %>% select(compound, chembl_parent, n_records, n_documents, median_uM, min_uM, max_uM), by = "compound") %>%
  left_join(mwt, by = c("chembl_parent" = "parent_chembl_id")) %>%
  mutate(screen_ug_per_mL_10uM = round(10 * mwt_parent / 1000, 2),
         published = ifelse(is.na(median_uM) | n_records == 0, "no ChEMBL record",
                            ifelse(median_uM <= 10, "median potency <= 10 uM", "median potency > 10 uM"))) %>%
  arrange(mean_rel)
print(af %>% select(compound, mean_rel, called, n_records, median_uM, min_uM, max_uM, screen_ug_per_mL_10uM, published) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())
write.csv(af %>% select(compound, layouts, mean_rel, fdr, called, n_records, n_documents, median_uM, min_uM, max_uM, mwt_parent,
                        screen_ug_per_mL_10uM, published) %>% mutate(across(where(is.numeric), ~ signif(.x, 4))),
          file.path(TAB, "r2_external_antifungal_potency.csv"), row.names = FALSE)
cat(sprintf("antifungals with ChEMBL potency <= 10 uM: %d, of which called: %d (%s); not called: %s\n",
            sum(af$published == "median potency <= 10 uM"), sum(af$called & af$published == "median potency <= 10 uM"),
            paste(af$compound[af$called & af$published == "median potency <= 10 uM"], collapse = "; "),
            paste(af$compound[!af$called & af$published == "median potency <= 10 uM"], collapse = "; ")))
