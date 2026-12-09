## =============================================================================
## 08_bayes_full_library.R  -  PLOS ONE revision
## Bayesian hierarchical model fitted to the FULL library (all compound units and all
## mock-compound control units, all 60 plate-runs), replacing the submitted model that
## was fitted only to the 18 pre-selected hits.
##   y_ur = mu + b_u + v_r + e_ur
##   y   : revised AUC_rel (positionally corrected, plate-scaled, well-corrected)
## Chains: 4 x ITER iterations (WARM warm-up); default 4000 / 2000.
##   b_u : unit effect, Student-t distributed (heavy tails allow true actives without
##         forcing strong shrinkage of the inactive bulk)
##   v_r : plate-run effect ~ N(0, s_run)
##   e   : Student-t residual
## Decision: P(b_u <= -0.20 | data) >= 0.95 (inhibition of at least 20%).
## This is a sensitivity analysis of the modelling assumptions, not an independent
## confirmation: it uses the same data as the frequentist analysis.
## =============================================================================
suppressMessages({library(brms); library(dplyr); library(posterior)})
args <- commandArgs(trailingOnly = TRUE)
ITER <- if (length(args)) as.integer(args[1]) else 4000
WARM <- if (length(args) > 1) as.integer(args[2]) else 2000
OUT <- "Continuacion_2026/Revision_PLOSONE"; TAB <- file.path(OUT, "output/tables")
nb <- readRDS(file.path(OUT, "data/wells_primary_normalized.rds"))
prim <- readRDS(file.path(OUT, "data/primary_results.rds"))
d <- nb %>% transmute(y, unit, run_id, unit_type)
cat(sprintf("observations %d | units %d | runs %d\n", nrow(d), n_distinct(d$unit), n_distinct(d$run_id)))
pri <- c(prior(normal(1, 0.1), class = "Intercept"),
         prior(normal(0, 0.3), class = "sd", group = "unit"),
         prior(normal(0, 0.1), class = "sd", group = "run_id"),
         prior(normal(0, 0.2), class = "sigma"),
         prior(gamma(2, 0.1), class = "nu"))
t0 <- Sys.time()
fit <- brm(y ~ 1 + (1 | gr(unit, dist = "student")) + (1 | run_id), data = d,
           family = student(), prior = pri, chains = 4, cores = 4, iter = ITER, warmup = WARM,
           seed = 2026, control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0,
           backend = "rstan")
cat(sprintf("brms fit: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(fit, file.path(OUT, "data/bayes_full_fit.rds"))

## ---- convergence --------------------------------------------------------------------
summ <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
npar <- nrow(summ)
div <- sum(rstan::get_divergent_iterations(fit$fit))
conv <- data.frame(parameters = npar, max_rhat = max(summ$rhat, na.rm = TRUE),
                   min_ess_bulk = min(summ$ess_bulk, na.rm = TRUE), min_ess_tail = min(summ$ess_tail, na.rm = TRUE),
                   divergent = div, draws = 4 * (ITER - WARM),
                   n_rhat_gt_1.01 = sum(summ$rhat > 1.01, na.rm = TRUE))
print(conv)

## ---- unit-level posterior summaries ----------------------------------------------------
re <- ranef(fit, summary = FALSE)$unit[, , "Intercept"]          # draws x units
pr_le <- colMeans(re <= -0.20); pr_neg <- colMeans(re < 0)
bt <- data.frame(unit = colnames(re), post_mean = colMeans(re),
                 lo95 = apply(re, 2, quantile, 0.025), hi95 = apply(re, 2, quantile, 0.975),
                 p_inhib20 = pr_le, p_inhib_any = pr_neg) %>%
  left_join(prim %>% select(unit, unit_type, compound, layout, mean_rel, fdr, call), by = "unit") %>%
  mutate(bayes_call = p_inhib20 >= 0.95)
cmp <- bt %>% filter(unit_type == "compound"); mck <- bt %>% filter(unit_type == "mock")
conv$bayes_calls <- sum(cmp$bayes_call); conv$freq_calls <- sum(cmp$call)
conv$both <- sum(cmp$bayes_call & cmp$call); conv$bayes_only <- sum(cmp$bayes_call & !cmp$call)
conv$freq_only <- sum(!cmp$bayes_call & cmp$call); conv$mock_bayes_calls <- sum(mck$bayes_call)
conv$mock_max_p_inhib20 <- max(mck$p_inhib20)
print(t(conv))
cat("Bayesian-only calls:\n"); print(cmp %>% filter(bayes_call, !call) %>% select(compound, mean_rel, fdr, p_inhib20))
cat("Frequentist-only calls:\n"); print(cmp %>% filter(!bayes_call, call) %>% select(compound, mean_rel, fdr, p_inhib20))
write.csv(conv, file.path(TAB, "bayes_full_convergence.csv"), row.names = FALSE)
write.csv(bt %>% mutate(across(where(is.numeric), ~ signif(.x, 4))), file.path(TAB, "bayes_full_units.csv"), row.names = FALSE)
cat(sprintf("posterior: sd(unit) = %.3f, nu(unit) = n/a, sd(run) = %.3f, sigma = %.3f, nu = %.1f\n",
            posterior_summary(fit, variable = "sd_unit__Intercept")[1],
            posterior_summary(fit, variable = "sd_run_id__Intercept")[1],
            posterior_summary(fit, variable = "sigma")[1], posterior_summary(fit, variable = "nu")[1]))
