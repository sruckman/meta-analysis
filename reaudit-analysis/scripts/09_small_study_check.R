# =============================================================================
# 09_small_study_check.R
# Why do smaller studies report weaker effects? (follow-up to 06)
# Tests whether the small-study effect is explained by the statistic each
# effect size came from (05 showed means and correlations are weaker).
#
# For each dataset (metafor, same model as 02):
#   - sample size by statistic type
#   - sqrt(1/n) slope alone (as in 06)
#   - sqrt(1/n) slope with statistic type also in the model
# If the slope shrinks toward zero once statistic type is included, the
# asymmetry reflects study design, not selective publication.
#
# Run 01 first. Set the R working directory to the root of the repository,
# then source("reaudit-analysis/scripts/09_small_study_check.R"). Minutes.
# =============================================================================

library(ape)
library(phytools)
library(metafor)

TREE_FILE <- "Excel Sheets/list.nwk"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
OUT_DIR   <- "reaudit-analysis/results"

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

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")
slopes <- list(); sizes <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  d$sqrt_inv_n <- sqrt(1 / d$Sample.Size)
  d$stat <- factor(d$Stat.Test, levels = c("mean", "r", "F", "t", "X2"))

  sizes[[nm]] <- data.frame(dataset = nm, statistic = levels(d$stat),
    k = as.integer(table(d$stat)),
    median_N = as.numeric(tapply(d$Sample.Size, d$stat, median)))
  cat("  median sample size by statistic type:\n"); print(sizes[[nm]][, -1], row.names = FALSE)

  V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(tree, corr = TRUE))
  f1 <- rma.mv(rho_b, V, mods = ~ sqrt_inv_n,        random = rl, R = RR, data = d, method = "REML")
  f2 <- rma.mv(rho_b, V, mods = ~ sqrt_inv_n + stat, random = rl, R = RR, data = d, method = "REML")
  get <- function(f, lab) {
    i <- which(rownames(f$b) == "sqrt_inv_n")
    data.frame(dataset = nm, model = lab, slope = f$b[i], lower = f$ci.lb[i], upper = f$ci.ub[i], p = f$pval[i])
  }
  slopes[[nm]] <- rbind(get(f1, "sqrt(1/n) alone"), get(f2, "sqrt(1/n) + statistic type"))
  print(slopes[[nm]][, -1], digits = 3, row.names = FALSE)
}

sl <- do.call(rbind, slopes); rownames(sl) <- NULL
sl[, 3:6] <- round(sl[, 3:6], 3)
sz <- do.call(rbind, sizes); rownames(sz) <- NULL
write.csv(sl, file.path(OUT_DIR, "results_small_study_check.csv"), row.names = FALSE)
write.csv(sz, file.path(OUT_DIR, "results_sample_size_by_statistic.csv"), row.names = FALSE)
cat("\nsqrt(1/n) slope with and without statistic type\n"); print(sl)
