# =============================================================================
# 05_source_breakdown.R
# Does the pooled effect depend on the statistic the effect size came from?
# (Reviewer 2, major comment 1.)
#
# For each of the four datasets, using the same metafor model as 02:
#   A. one estimate per statistic type (mean, r, t, F, X2) and an omnibus test
#      of whether the types differ (QM test)
#   B. the pooled effect without t and X2 effects
#   C. the pooled effect using only means and r, the two sources whose sign is
#      built into the statistic rather than assigned from the paper's text
#
# Run 01_effect_sizes.R first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/05_source_breakdown.R").
# metafor only, so it runs in a few minutes.
# =============================================================================

library(ape)
library(phytools)
library(metafor)

TREE_FILE <- "Excel Sheets/list.nwk"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
OUT_DIR   <- "reaudit-analysis/results"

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

fit_model <- function(d, mods = NULL) {
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  V <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(tree, corr = TRUE))
  if (is.null(mods)) {
    rma.mv(rho_b, V, random = rl, R = RR, data = d, method = "REML")
  } else {
    rma.mv(rho_b, V, mods = mods, random = rl, R = RR, data = d, method = "REML")
  }
}
row_out <- function(nm, subset, d, fit) {
  data.frame(dataset = nm, subset = subset, k = nrow(d),
             studies = length(unique(sub(" - .*$", "", d$Study))),
             r = fit$b[1], lower = fit$ci.lb[1], upper = fit$ci.ub[1], p = fit$pval[1])
}

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")
by_type <- list(); pooled <- list(); omni <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  d$stat <- factor(d$Stat.Test, levels = c("mean", "r", "F", "t", "X2"))
  cat("  effects per statistic type:\n"); print(table(d$stat))

  # A. estimate per statistic type, and omnibus test
  f_means <- fit_model(d, mods = ~ stat - 1)
  f_test  <- fit_model(d, mods = ~ stat)
  cf <- coef(summary(f_means)); lv <- sub("^stat", "", rownames(cf))
  by_type[[nm]] <- data.frame(dataset = nm, statistic = lv, k = as.integer(table(d$stat)[lv]),
                              r = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
  omni[[nm]] <- data.frame(dataset = nm, QM = f_test$QM, df = f_test$QMdf[1], p = f_test$QMp)
  cat(sprintf("  do statistic types differ? QM = %.2f, df = %d, p = %.3f\n",
              f_test$QM, f_test$QMdf[1], f_test$QMp))

  # pooled: all, without t and X2, means and r only
  d_all <- d
  d_not <- d[!d$Stat.Test %in% c("t", "X2"), ]
  d_sgn <- d[d$Stat.Test %in% c("mean", "r"), ]
  pooled[[nm]] <- rbind(
    row_out(nm, "all effects",           d_all, fit_model(d_all)),
    row_out(nm, "without t and X2",      d_not, fit_model(d_not)),
    row_out(nm, "means and r only",      d_sgn, fit_model(d_sgn)))
  print(pooled[[nm]][, -1], digits = 3)
}

rnd <- function(x, cols) { x[, cols] <- round(x[, cols], 3); x }
bt <- rnd(do.call(rbind, by_type), c("r", "lower", "upper", "p"))
po <- rnd(do.call(rbind, pooled),  c("r", "lower", "upper", "p"))
om <- rnd(do.call(rbind, omni),    c("QM", "p"))
rownames(bt) <- rownames(po) <- rownames(om) <- NULL
write.csv(bt, file.path(OUT_DIR, "results_source_by_statistic.csv"), row.names = FALSE)
write.csv(po, file.path(OUT_DIR, "results_source_pooled_subsets.csv"), row.names = FALSE)
write.csv(om, file.path(OUT_DIR, "results_source_omnibus.csv"), row.names = FALSE)
cat("\nDo statistic types differ? (omnibus)\n"); print(om)
cat("\nEstimate per statistic type\n"); print(bt)
cat("\nPooled effect by subset\n"); print(po)
