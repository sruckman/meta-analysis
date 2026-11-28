# =============================================================================
# 04_mcmc_diagnostics.R
# Convergence checks and posterior summaries for the full-chain MCMCglmm models
# saved by 02_run_models.R:
#   - effective sample sizes for the intercept and every variance component
#   - posterior means and 95% HPD intervals of the variance components
#   - posterior probability that the pooled effect is positive, P(r > 0)
#
# Run 02_run_models.R (CHAIN_LENGTH = "full") first. Set the R working directory
# to the root of the repository, then
# source("reaudit-analysis/scripts/04_mcmc_diagnostics.R").
# =============================================================================

library(MCMCglmm)

MODEL_DIR <- "reaudit-analysis/results/models"
OUT_DIR   <- "reaudit-analysis/results"
sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")

out <- list()
for (nm in sets) {
  m <- readRDS(file.path(MODEL_DIR, paste0("mcmc_", nm, "_full.rds")))
  z <- mcmc(as.numeric(m$Sol[, "(Intercept)"]))
  out[[nm]] <- data.frame(
    dataset        = nm,
    component      = c("intercept (Fisher Z)", colnames(m$VCV)),
    posterior_mean = c(mean(z), colMeans(m$VCV)),
    lower_95       = c(HPDinterval(z)[1], HPDinterval(m$VCV)[, 1]),
    upper_95       = c(HPDinterval(z)[2], HPDinterval(m$VCV)[, 2]),
    eff_samp       = c(effectiveSize(z), effectiveSize(m$VCV)),
    P_r_positive   = c(mean(z > 0), rep(NA, ncol(m$VCV))))
  cat(sprintf("%-28s P(r > 0) = %.3f   smallest effective size = %.0f\n",
              nm, mean(z > 0), min(out[[nm]]$eff_samp)))
  if (nm == "main") plot(m$VCV)   # trace and density plots for the main model
}

res <- do.call(rbind, out); rownames(res) <- NULL
res[, 3:5] <- signif(res[, 3:5], 4)
res$eff_samp <- round(res$eff_samp)
res$P_r_positive <- round(res$P_r_positive, 3)
write.csv(res, file.path(OUT_DIR, "results_mcmc_diagnostics.csv"), row.names = FALSE)
print(res)
