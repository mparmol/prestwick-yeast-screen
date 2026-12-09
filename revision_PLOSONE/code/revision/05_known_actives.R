## =============================================================================
## 05_known_actives.R  -  PLOS ONE revision
## External (pipeline-independent) reference sets, defined by pharmacological class
## from the compound names only, before looking at screen results:
##   R1  antifungal agents (azoles, allylamines/benzylamines, morpholines, polyenes,
##       pyrimidine analogues, hydroxypyridones, griseofulvin, thiocarbamates, haloprogin)
##   R2  antiseptics / disinfectants (ATC D08A-type agents incl. quinoline antiseptics,
##       biguanides, quaternary ammonium compounds, organomercurials, phenolic biocides)
## Reports recall of R1/R2 under the revised and the submitted (legacy) hit calls, the
## AUROC of each method's score against R1 (whole library as background), and the list
## of reference compounds that were NOT called ("missed known actives").
## =============================================================================
source("Continuacion_2026/Revision_PLOSONE/R/functions.R")
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
R1 <- c("Amorolfine hydrochloride", "Amphotericin B", "Bifonazole", "Butenafine Hydrochloride",
        "Butoconazole nitrate", "Chlormidazole", "Ciclopirox ethanolamine", "Climbazole",
        "Clotrimazole", "Econazole nitrate", "Enilconazole", "Fluconazole", "Flucytosine",
        "Griseofulvin", "Haloprogin", "Isoconazole", "Itraconazole", "Ketoconazole",
        "Lanoconazole", "Miconazole", "Naftifine hydrochloride", "Nystatine", "Oxiconazole Nitrate",
        "Sertaconazole nitrate", "Sulconazole nitrate", "Terbinafine", "Terconazole",
        "Tioconazole", "Tolnaftate", "Voriconazole")
R2 <- c("Alexidine dihydrochloride", "Benzethonium chloride", "Methyl benzethonium chloride",
        "Chlorhexidine", "Hexachlorophene", "Thimerosal", "Merbromin", "Triclosan",
        "Dequalinium dichloride", "Thonzonium bromide", "Clioquinol", "Chlorquinaldol",
        "Chloroxine", "Nitroxoline", "Ethacridine lactate", "Bithionol")
prim <- readRDS(file.path(OUT, "data/primary_results.rds")) %>% filter(unit_type == "compound")
lib_names <- unique(prim$compound)
stopifnot(all(R1 %in% lib_names), all(R2 %in% lib_names))
prim$R1 <- prim$compound %in% R1; prim$R2 <- prim$compound %in% R2
leg <- read.csv(file.path(TAB, "legacy_reimplementation_51runs.csv"))
prim$legacy_tested <- prim$compound %in% leg$unit
prim$legacy_call <- prim$compound %in% leg$unit[leg$call_legacy]
prim$legacy_core18 <- prim$legacy_call & !prim$compound %in% c("Chicago sky blue 6B",
                                       "Tiratricol, 3,3',5-triiodothyroacetic acid")
summ <- function(set, lab) {
  d <- prim %>% filter(.data[[set]])
  data.frame(reference = lab, n_in_library = n_distinct(d$compound),
             n_on_submitted_layouts = n_distinct(d$compound[d$legacy_tested]),
             revised_called = n_distinct(d$compound[d$call]),
             submitted_core18_called = n_distinct(d$compound[d$legacy_core18]))
}
rec <- bind_rows(summ("R1", "R1 antifungal agents"), summ("R2", "R2 antiseptics/disinfectants"))
print(rec)
write.csv(rec, file.path(TAB, "known_actives_recall.csv"), row.names = FALSE)

## AUROC against R1 (score = 1 - mean AUC_rel, i.e. inhibition), compound names collapsed
by_name <- prim %>% group_by(compound) %>% summarise(inhib = max(1 - mean_rel), R1 = any(R1), R2 = any(R2),
                                                      .groups = "drop")
au <- function(lab, score) as.numeric(pROC::auc(pROC::roc(lab, score, quiet = TRUE, direction = "<")))
cat(sprintf("AUROC (revised inhibition score) for R1: %.3f ; for R1+R2: %.3f\n",
            au(by_name$R1, by_name$inhib), au(by_name$R1 | by_name$R2, by_name$inhib)))
missed <- prim %>% filter(R1 | R2, !call) %>%
  transmute(compound, reference = ifelse(R1, "R1 antifungal", "R2 antiseptic"), layout, position,
            n_rep, mean_AUC_rel = round(mean_rel, 3), p = signif(p, 3), fdr = signif(fdr, 3),
            submitted_status = ifelse(!legacy_tested, "not analysed (layout 1/18)",
                                      ifelse(legacy_core18, "core hit", "not called"))) %>%
  arrange(reference, mean_AUC_rel)
called <- prim %>% filter(R1 | R2, call) %>% transmute(compound, reference = ifelse(R1, "R1", "R2"),
                                                       layout, mean_AUC_rel = round(mean_rel, 3))
cat("Reference compounds called:\n"); print(called, row.names = FALSE)
cat("Reference compounds NOT called:\n"); print(missed, row.names = FALSE)
write.csv(missed, file.path(TAB, "known_actives_missed.csv"), row.names = FALSE)
write.csv(data.frame(compound = c(R1, R2), set = c(rep("R1", length(R1)), rep("R2", length(R2)))),
          file.path(TAB, "known_actives_reference_sets.csv"), row.names = FALSE)
saveRDS(list(R1 = R1, R2 = R2), file.path(OUT, "data/reference_sets.rds"))
