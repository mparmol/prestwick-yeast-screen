## =============================================================================
## 08b_bayes_decision_convergence.R  -  convergence of the decision-relevant units of the
## full-library Bayesian model (units with posterior probability of >= 20% inhibition
## above 0.5), appended to bayes_full_convergence.csv
## =============================================================================
suppressMessages({library(brms); library(posterior); library(dplyr)})
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
fit <- readRDS(file.path(OUT, "data/bayes_full_fit.rds"))
s <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
bt <- read.csv(file.path(TAB, "bayes_full_units.csv"))
v <- paste0("r_unit[", bt$unit[bt$p_inhib20 > 0.5 & bt$unit_type == "compound"], ",Intercept]")
d <- s %>% filter(variable %in% v)
cv <- read.csv(file.path(TAB, "bayes_full_convergence.csv"))
cv$n_decision_units <- nrow(d); cv$decision_max_rhat <- max(d$rhat)
cv$decision_min_ess_bulk <- min(d$ess_bulk); cv$decision_min_ess_tail <- min(d$ess_tail)
cv$rhat_gt_1.01_parameters <- paste(s$variable[s$rhat > 1.01], collapse = "; ")
write.csv(cv, file.path(TAB, "bayes_full_convergence.csv"), row.names = FALSE)
print(t(cv))
