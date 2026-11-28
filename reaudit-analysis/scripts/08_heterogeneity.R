# =============================================================================
# 08_heterogeneity.R
# Heterogeneity and phylogenetic signal from the full-chain MCMCglmm models
# (Nakagawa & Santos 2012), for all four datasets:
#   I2_phylo, I2_study, I2_effect: share of total variance from phylogeny,
#     study and individual effect sizes
#   I2_total: all three together
#   H2: phylogenetic signal = phylo / (phylo + study + effect), as in 2024
#
# Total variance = phylo + study + effect + typical sampling variance, where the
# typical sampling variance comes from each effect's known SE of Fisher's Z
# (Nakagawa & Santos 2012, eq. 22). The 2024 analysis used the estimated
# us(SE_Z):units component in place of the sampling variance and left the
# effect-level (units) variance out of total heterogeneity, which is why it
# reported total I2 of about 3%.
#
# Uses saved models only, so it runs in seconds. Run 02 (full chains) first.
# Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/08_heterogeneity.R").
# =============================================================================

library(MCMCglmm)

ES_DIR    <- "reaudit-analysis/results/effect_sizes"
MODEL_DIR <- "reaudit-analysis/results/models"
OUT_DIR   <- "reaudit-analysis/results"
sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")

summ <- function(x) c(mean = mean(x), HPDinterval(mcmc(x))[1, ])
out <- list()
for (nm in sets) {
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")))
  m <- readRDS(file.path(MODEL_DIR, paste0("mcmc_", nm, "_full.rds")))
  if (nrow(d) != nrow(m$X)) warning(nm, ": data rows differ from model rows")
  w <- 1 / d$SE_Z^2; k <- length(w)
  s2 <- (k - 1) * sum(w) / (sum(w)^2 - sum(w^2))     # typical sampling variance
  A <- m$VCV[, "animal"]; S <- m$VCV[, "Authors"]; U <- m$VCV[, "units"]
  tot <- A + S + U + s2
  stats <- list(I2_phylo = 100 * A / tot, I2_study = 100 * S / tot, I2_effect = 100 * U / tot,
                I2_total = 100 * (A + S + U) / tot, H2_phylo_signal = A / (A + S + U))
  out[[nm]] <- do.call(rbind, lapply(names(stats), function(s)
    data.frame(dataset = nm, measure = s, t(summ(stats[[s]])), check.names = FALSE)))
}
res <- do.call(rbind, out); rownames(res) <- NULL
names(res)[3:5] <- c("posterior_mean", "lower_95", "upper_95")
res[, 3:5] <- round(res[, 3:5], 3)
write.csv(res, file.path(OUT_DIR, "results_heterogeneity.csv"), row.names = FALSE)
print(res)
