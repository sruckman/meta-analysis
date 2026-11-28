# =============================================================================
# 02_run_models.R
# Pooled color-aggression effect for the four re-audit datasets:
#   1. main                         corrected original rows (main analysis)
#   2. main_plus_added              + effects found during re-extraction
#   3. main_no_domestic             main without dog, chicken, lab mouse, anemone
#   4. main_plus_added_no_domestic  2 without those species
#
# Two methods per dataset (same as the reply):
#   A. MCMCglmm on Fisher's Z, phylogeny + study (Authors) random effects,
#      same model and priors as the original paper
#   B. metafor::rma.mv on r with a phylogenetic correlation matrix
#      (the framework used by Sanchez-Tojar & D'Amelio 2026)
#
# Run 01_effect_sizes.R first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/02_run_models.R").
# =============================================================================

library(ape)
library(phytools)
library(metafor)
library(MCMCglmm)

TREE_FILE <- "Excel Sheets/list.nwk"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
OUT_DIR   <- "reaudit-analysis/results"
MODEL_DIR <- "reaudit-analysis/results/models"
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)
RUN_MCMC  <- TRUE        # set FALSE to run only the quick metafor models
CHAIN_LENGTH <- "full"   # "full" for the paper (hours); "short" (~minutes per model) to check

if (CHAIN_LENGTH == "short") {
  N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else {
  N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000
}

# --- phylogeny (same processing as the original analysis) ---------------------
tree_all <- read.tree(TREE_FILE)
tree_all <- root(tree_all, "Phymactis_clematis")
tree_all <- force.ultrametric(tree_all)
tree_all$edge.length[tree_all$edge.length == 0] <- 0.000001
tree_all$tip.label <- gsub("_", " ", tree_all$tip.label)

# Species in the data but missing from the tree: add as sister to a congener.
# (Haplochromis omnicaeruleus, Dijkstra 2009b, was missing from the original tree,
#  so the original analysis silently dropped that study.)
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
results <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  d$StudyID <- sub(" - .*$", "", d$Study)
  d$obs <- seq_len(nrow(d))

  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) {
    tree_all <- add_congener(tree_all, sp)
    if (sp %in% tree_all$tip.label) cat("  Added to tree as sister to a congener:", sp, "\n")
  }
  missing_sp <- setdiff(unique(d$animal), tree_all$tip.label)
  if (length(missing_sp)) {
    cat("  WARNING - species not in tree, dropped:", paste(missing_sp, collapse = "; "), "\n")
    d <- d[!d$animal %in% missing_sp, ]
  }
  # prune the tree to the species in this dataset
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal  <- factor(d$animal)
  d$Authors <- factor(d$Authors)
  k <- nrow(d); n_st <- length(unique(d$StudyID)); n_sp <- length(unique(d$animal))

  # B. metafor, raw r: same structure as Sanchez-Tojar & D'Amelio (2026):
  #    species (non-phylogenetic) + species (phylogenetic) + study + effect,
  #    with sampling covariance among effects from the same study (rho = 0.5)
  phylo_cor <- vcv(tree, corr = TRUE)
  d$species_phylo <- d$animal
  V <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  fit <- rma.mv(rho_b, V, random = list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs),
                R = list(species_phylo = phylo_cor), data = d, method = "REML")
  pr <- predict(fit)
  # total I2 (Nakagawa & Santos 2012), typical sampling variance from 1/vi
  wi <- 1 / d$vi_r
  s2_typ <- (k - 1) * sum(wi) / (sum(wi)^2 - sum(wi^2))
  I2 <- 100 * sum(fit$sigma2) / (sum(fit$sigma2) + s2_typ)
  results[[paste(nm, "metafor")]] <- data.frame(
    dataset = nm, method = "metafor rma.mv (r, phylo)", k = k, studies = n_st, species = n_sp,
    r = pr$pred, lower = pr$ci.lb, upper = pr$ci.ub, PI_lower = pr$pi.lb, PI_upper = pr$pi.ub,
    I2_total = I2)
  cat(sprintf("  metafor: r = %.3f [%.3f, %.3f], PI [%.3f, %.3f], I2 = %.1f%%, k = %d, studies = %d\n",
              pr$pred, pr$ci.lb, pr$ci.ub, pr$pi.lb, pr$pi.ub, I2, k, n_st))

  # A. MCMCglmm, Fisher's Z (original model)
  if (RUN_MCMC) {
    set.seed(2026)
    mod <- MCMCglmm(Fisher_Z ~ 1, random = ~ animal + Authors + us(SE_Z):units,
                    data = d, pedigree = tree, prior = prior.ex,
                    nitt = N_ITT, thin = N_THIN, burnin = N_BURN, verbose = FALSE)
    z <- as.numeric(mod$Sol[, "(Intercept)"]); hpd <- HPDinterval(mcmc(z))
    results[[paste(nm, "MCMCglmm")]] <- data.frame(
      dataset = nm, method = paste0("MCMCglmm (Fisher Z, ", CHAIN_LENGTH, " chain)"), k = k,
      studies = n_st, species = n_sp, r = tanh(mean(z)), lower = tanh(hpd[1]), upper = tanh(hpd[2]),
      PI_lower = NA, PI_upper = NA, I2_total = NA)
    cat(sprintf("  MCMCglmm: r = %.3f [%.3f, %.3f]\n", tanh(mean(z)), tanh(hpd[1]), tanh(hpd[2])))
    saveRDS(mod, file.path(MODEL_DIR, paste0("mcmc_", nm, "_", CHAIN_LENGTH, ".rds")))
  }
}

res <- do.call(rbind, results); rownames(res) <- NULL
res[, c("r","lower","upper","PI_lower","PI_upper","I2_total")] <-
  round(res[, c("r","lower","upper","PI_lower","PI_upper","I2_total")], 3)
write.csv(res, file.path(OUT_DIR, "results_four_datasets.csv"), row.names = FALSE)
print(res)
