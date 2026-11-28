# =============================================================================
# 06_pubbias_year.R
# Publication bias and time-lag (publication year) tests on the re-audited data.
# Same three tests as the first reply (response-analysis/), rerun on all four
# datasets:
#   1. Publication year moderator (does the effect change over time?)
#   2. Small-study effects: sqrt(1/n) as a moderator (Nakagawa et al. 2022)
#   3. Egger's regression on meta-analytic residuals, plus trim-and-fill on the
#      residuals (as in the original paper and the first reply)
#
# metafor (r) for all three; MCMCglmm (Fisher's Z) for tests 1 and 2.
# Publication year is centered on its mean, so the intercept is the effect in an
# average year. The slope is unchanged by centering.
#
# Run 01_effect_sizes.R first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/06_pubbias_year.R").
# metafor part: minutes. MCMCglmm part: set RUN_MCMC / CHAIN_LENGTH below
# (8 full-chain models, several hours; run overnight).
# =============================================================================

library(ape)
library(phytools)
library(metafor)
library(meta)
library(MCMCglmm)

TREE_FILE    <- "Excel Sheets/list.nwk"
ES_DIR       <- "reaudit-analysis/results/effect_sizes"
OUT_DIR      <- "reaudit-analysis/results"
MODEL_DIR    <- "reaudit-analysis/results/models"
RUN_MCMC     <- TRUE
CHAIN_LENGTH <- "full"   # "full" for the paper (hours); "short" to check
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)

if (CHAIN_LENGTH == "short") {
  N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else {
  N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000
}

# --- phylogeny (same as 02) --------------------------------------------------
tree_all <- read.tree(TREE_FILE)
tree_all <- root(tree_all, "Phymactis_clematis")
tree_all <- force.ultrametric(tree_all)
tree_all$edge.length[tree_all$edge.length == 0] <- 0.000001
tree_all$tip.label <- gsub("_", " ", tree_all$tip.label)
add_congener <- function(tr, sp) {
  genus <- sub(" .*$", "", sp)
  mates <- tr$tip.label[sub(" .*$", "", tr$tip.label) == genus]
  if (!length(mates)) return(tr)
  w <- which(tr$tip.label == mates[1])
  el <- tr$edge.length[which(tr$edge[, 2] == w)]
  bind.tip(tr, sp, edge.length = el / 2, where = w, position = el / 2)
}

prior.ex <- list(
  G = list(G1 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G2 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G3 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5)),
  R = list(V = 1, nu = 0.02))

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")
mods_out <- list(); egger_out <- list(); data_list <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  d$year_c <- as.numeric(d$Publication.Year) - mean(as.numeric(d$Publication.Year))
  d$sqrt_inv_n <- sqrt(1 / d$Sample.Size)

  V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(tree, corr = TRUE))

  # --- metafor: year and sqrt(1/n) moderators --------------------------------
  for (mv in c("year_c", "sqrt_inv_n")) {
    f <- rma.mv(rho_b, V, mods = as.formula(paste("~", mv)), random = rl, R = RR,
                data = d, method = "REML")
    cf <- coef(summary(f))
    mods_out[[paste(nm, mv, "metafor")]] <- data.frame(
      dataset = nm, test = ifelse(mv == "year_c", "publication year", "sqrt(1/n)"),
      method = "metafor (r)", term = c("intercept", mv),
      estimate = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
    cat(sprintf("  metafor %-10s slope = %.4f [%.4f, %.4f], p = %.3f\n",
                mv, cf$estimate[2], cf$ci.lb[2], cf$ci.ub[2], cf$pval[2]))
  }

  # --- metafor: Egger's regression on residuals + trim-and-fill ---------------
  f0 <- rma.mv(rho_b, V, random = rl, R = RR, data = d, method = "REML")
  res <- as.numeric(residuals(f0)); se <- sqrt(d$vi_r); prec <- 1 / se
  eg <- summary(glm(I(res * prec) ~ prec, family = "gaussian"))$coefficients
  tf <- trimfill(metagen(TE = res, seTE = se))
  egger_out[[nm]] <- data.frame(
    dataset = nm, egger_intercept = eg["(Intercept)", "Estimate"],
    egger_intercept_p = eg["(Intercept)", "Pr(>|t|)"],
    egger_slope = eg["prec", "Estimate"], egger_slope_p = eg["prec", "Pr(>|t|)"],
    trimfill_k_added = tf$k - nrow(d), trimfill_side = ifelse(tf$k > nrow(d), tf$left, NA))
  cat(sprintf("  Egger intercept = %.3f (p = %.3f); trim-and-fill adds %d effects\n",
              eg["(Intercept)", "Estimate"], eg["(Intercept)", "Pr(>|t|)"], tf$k - nrow(d)))

  data_list[[nm]] <- list(d = d, tree = tree)
}

eo <- do.call(rbind, egger_out); rownames(eo) <- NULL
eo[, 2:5] <- signif(eo[, 2:5], 4)
write.csv(eo, file.path(OUT_DIR, "results_pubbias_egger_trimfill.csv"), row.names = FALSE)
cat("\nEgger's regression on residuals and trim-and-fill\n"); print(eo)
mo <- do.call(rbind, mods_out); rownames(mo) <- NULL
write.csv(mo, file.path(OUT_DIR, "results_pubbias_year_moderators.csv"), row.names = FALSE)
cat("\nYear and sqrt(1/n) moderators (metafor)\n"); print(mo, digits = 4)

# --- MCMCglmm: year and sqrt(1/n) moderators (the long part) -----------------
if (RUN_MCMC) for (nm in sets) {
  d <- data_list[[nm]]$d; tree <- data_list[[nm]]$tree
    for (mv in c("year_c", "sqrt_inv_n")) {
      set.seed(2026)
      mod <- MCMCglmm(as.formula(paste("Fisher_Z ~", mv)),
                      random = ~ animal + Authors + us(SE_Z):units,
                      data = d, pedigree = tree, prior = prior.ex,
                      nitt = N_ITT, thin = N_THIN, burnin = N_BURN, verbose = FALSE)
      hpd <- HPDinterval(mod$Sol)
      mods_out[[paste(nm, mv, "MCMCglmm")]] <- data.frame(
        dataset = nm, test = ifelse(mv == "year_c", "publication year", "sqrt(1/n)"),
        method = paste0("MCMCglmm (Fisher Z, ", CHAIN_LENGTH, ")"), term = c("intercept", mv),
        estimate = colMeans(mod$Sol), lower = hpd[, 1], upper = hpd[, 2],
        p = apply(mod$Sol, 2, function(z) 2 * min(mean(z > 0), mean(z < 0))))
      cat(sprintf("  MCMCglmm %-10s slope = %.4f [%.4f, %.4f]\n",
                  mv, mean(mod$Sol[, 2]), hpd[2, 1], hpd[2, 2]))
      saveRDS(mod, file.path(MODEL_DIR, paste0("mcmc_", mv, "_", nm, "_", CHAIN_LENGTH, ".rds")))
    }
}

mo <- do.call(rbind, mods_out); rownames(mo) <- NULL
mo[, c("estimate", "lower", "upper", "p")] <- signif(mo[, c("estimate", "lower", "upper", "p")], 4)
eo <- do.call(rbind, egger_out); rownames(eo) <- NULL
eo[, 2:5] <- signif(eo[, 2:5], 4)
write.csv(mo, file.path(OUT_DIR, "results_pubbias_year_moderators.csv"), row.names = FALSE)
write.csv(eo, file.path(OUT_DIR, "results_pubbias_egger_trimfill.csv"), row.names = FALSE)
cat("\nYear and sqrt(1/n) moderators\n"); print(mo)
cat("\nEgger's regression on residuals and trim-and-fill\n"); print(eo)
