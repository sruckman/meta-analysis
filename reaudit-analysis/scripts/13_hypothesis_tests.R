# =============================================================================
# 13_hypothesis_tests.R
# Direct tests of the two mechanisms named in the 2024 Introduction.
#
#   A. Melanocortin pleiotropy predicts that eumelanin-based color is more
#      strongly associated with aggression than other color types.
#      Moderator: eumelanin vs all other color classes (two levels).
#      Sensitivity: unknown color recoded as eumelanin, as in the 2024 paper.
#   B. Carotenoid condition dependence predicts that the carotenoid association
#      weakens when studies account for condition.
#      (1) carotenoid effects only, moderator: condition measured or not
#      (2) all effects, carotenoid (yes/no) x condition measured interaction
#
# metafor (r) with the 02 random-effects structure, all four datasets. Minutes.
# Run 01 first. Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/13_hypothesis_tests.R").
# =============================================================================

library(ape)
library(phytools)
library(metafor)

TREE_FILE <- "Excel Sheets/list.nwk"
DATA_DIR  <- "reaudit-analysis/data"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
OUT_DIR   <- "reaudit-analysis/results"

# --- color class and condition for every row ---------------------------------
read_src <- function(f) read.csv(file.path(DATA_DIR, f), check.names = FALSE,
                                 stringsAsFactors = FALSE, encoding = "UTF-8")
cols <- c("Study", "Classification", "Eu_Pheomelanin", "Condition")
src <- rbind(cbind(read_src("corrected_dataset.csv")[, cols], set = "main"),
             cbind(read_src("corrected_dataset_sensitivity_additions.csv")[, cols], set = "added"))
src$key <- paste(src$set, src$Study)
src$color <- tolower(trimws(ifelse(src$Eu_Pheomelanin %in% c("N/A", "", NA),
                                   src$Classification, src$Eu_Pheomelanin)))
src$condition_measured <- ifelse(trimws(src$Condition) == "None measured", "not measured", "measured")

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
fit <- function(d, mods = NULL) {
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(tree, corr = TRUE))
  if (is.null(mods)) rma.mv(rho_b, V, random = rl, R = RR, data = d, method = "REML")
  else rma.mv(rho_b, V, mods = mods, random = rl, R = RR, data = d, method = "REML")
}
levels_tab <- function(f, nm, test, var, d) {
  cf <- coef(summary(f)); lv <- sub(paste0("^", var), "", rownames(cf))
  data.frame(dataset = nm, test = test, level = lv, k = as.integer(table(d[[var]])[lv]),
             r = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
}

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")
est <- list(); tests <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  i <- match(paste(d$set, d$Study), src$key)
  d$color <- src$color[i]; d$condition_measured <- src$condition_measured[i]

  # A. eumelanin vs other (and with unknown recoded as eumelanin)
  for (v in c("eu", "eu_unknown")) {
    d[[v]] <- factor(ifelse(d$color == "eumelanin" | (v == "eu_unknown" & d$color == "unknown"),
                            "eumelanin", "other"), levels = c("other", "eumelanin"))
    lab <- if (v == "eu") "A. eumelanin vs other" else "A. eumelanin (incl. unknown) vs other"
    f1 <- fit(d, as.formula(paste("~", v)))
    est[[paste(nm, v)]] <- levels_tab(fit(d, as.formula(paste("~", v, "- 1"))), nm, lab, v, d)
    tests[[paste(nm, v)]] <- data.frame(dataset = nm, test = lab, term = "eumelanin minus other",
      k = nrow(d), estimate = f1$b[2], lower = f1$ci.lb[2], upper = f1$ci.ub[2], p = f1$pval[2])
    cat(sprintf("  %-40s difference = %.3f [%.3f, %.3f], p = %.3f\n", lab, f1$b[2], f1$ci.lb[2], f1$ci.ub[2], f1$pval[2]))
  }

  # B1. carotenoid effects only: condition measured vs not
  dc <- d[d$color == "carotenoid", ]
  dc$condition_measured <- factor(dc$condition_measured, levels = c("not measured", "measured"))
  if (length(unique(dc$condition_measured)) == 2) {
    f2 <- fit(dc, ~ condition_measured)
    est[[paste(nm, "B1")]] <- levels_tab(fit(dc, ~ condition_measured - 1), nm, "B1. carotenoid: condition", "condition_measured", dc)
    tests[[paste(nm, "B1")]] <- data.frame(dataset = nm, test = "B1. carotenoid: condition", term = "measured minus not measured",
      k = nrow(dc), estimate = f2$b[2], lower = f2$ci.lb[2], upper = f2$ci.ub[2], p = f2$pval[2])
    cat(sprintf("  %-40s difference = %.3f [%.3f, %.3f], p = %.3f (k = %d)\n", "B1. carotenoid: condition measured",
                f2$b[2], f2$ci.lb[2], f2$ci.ub[2], f2$pval[2], nrow(dc)))
  }

  # B2. all effects: carotenoid x condition interaction
  d$carot <- factor(ifelse(d$color == "carotenoid", "carotenoid", "other"), levels = c("other", "carotenoid"))
  d$cond  <- factor(d$condition_measured, levels = c("not measured", "measured"))
  f3 <- fit(d, ~ carot * cond)
  j <- which(rownames(f3$b) == "carotcarotenoid:condmeasured")
  tests[[paste(nm, "B2")]] <- data.frame(dataset = nm, test = "B2. carotenoid x condition", term = "interaction",
    k = nrow(d), estimate = f3$b[j], lower = f3$ci.lb[j], upper = f3$ci.ub[j], p = f3$pval[j])
  cat(sprintf("  %-40s interaction = %.3f [%.3f, %.3f], p = %.3f\n", "B2. carotenoid x condition",
              f3$b[j], f3$ci.lb[j], f3$ci.ub[j], f3$pval[j]))
}

rnd <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], round, 3); rownames(x) <- NULL; x }
tt <- rnd(do.call(rbind, tests)); ee <- rnd(do.call(rbind, est))
write.csv(tt, file.path(OUT_DIR, "results_hypothesis_tests.csv"), row.names = FALSE)
write.csv(ee, file.path(OUT_DIR, "results_hypothesis_estimates.csv"), row.names = FALSE)
cat("\nTests\n"); print(tt)
cat("\nEstimates by level\n"); print(ee)
