# =============================================================================
# 15_sparrow_hypothesis_tests.R
# The 13_hypothesis_tests.R mechanism tests on the two house sparrow
# sensitivity datasets from 14_sparrow_sensitivity.R.
#
#   A. eumelanin vs other color classes (and with unknown recoded as eumelanin).
#      The house sparrow bib is coded eumelanin, as McGraw et al. (2003) is in
#      our own dataset.
#   B1. carotenoid effects only: condition measured vs not. The sparrow effects
#      are not carotenoid, so B1 is identical to 13 by construction; it is run
#      here only to confirm that.
#   B2 (carotenoid x condition across all effects) is not run: it would need
#      condition coded for the 12 sparrow papers, which Sanchez-Tojar et al.
#      (2018) do not provide.
#
# metafor (r), same random-effects structure as 02 and 13. Minutes.
# Run 01 and 14 first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/15_sparrow_hypothesis_tests.R").
# =============================================================================

library(ape)
library(phytools)
library(metafor)

TREE_FILE <- "Excel Sheets/list.nwk"
DATA_DIR  <- "reaudit-analysis/data"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
OUT_DIR   <- "reaudit-analysis/results"

read_src <- function(f) read.csv(file.path(DATA_DIR, f), check.names = FALSE,
                                 stringsAsFactors = FALSE, encoding = "UTF-8")
cols <- c("Study", "Classification", "Eu_Pheomelanin", "Condition")
src <- rbind(cbind(read_src("corrected_dataset.csv")[, cols], set = "main"),
             cbind(read_src("corrected_dataset_sensitivity_additions.csv")[, cols], set = "added"))
src$key <- paste(src$set, src$Study)
src$color <- tolower(trimws(ifelse(src$Eu_Pheomelanin %in% c("N/A", "", NA),
                                   src$Classification, src$Eu_Pheomelanin)))
src$condition_measured <- ifelse(trimws(src$Condition) == "None measured", "not measured", "measured")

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
fit <- function(d, mods) {
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  V <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rma.mv(rho_b, V, mods = mods, random = list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs),
         R = list(species_phylo = vcv(tree, corr = TRUE)), data = d, method = "REML")
}
levels_tab <- function(f, nm, test, var, d) {
  cf <- coef(summary(f)); lv <- sub(paste0("^", var), "", rownames(cf))
  data.frame(dataset = nm, test = test, level = lv, k = as.integer(table(d[[var]])[lv]),
             r = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
}

sets <- c("main_plus_sparrows", "main_plus_added_plus_sparrows")
est <- list(); tests <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  i <- match(paste(d$set, d$Study), src$key)
  d$color <- src$color[i]; d$condition_measured <- src$condition_measured[i]
  d$color[d$set == "sparrow_ST2018"] <- "eumelanin"     # house sparrow bib
  stopifnot(!any(is.na(d$color)))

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

  dc <- d[d$color == "carotenoid", ]
  dc$condition_measured <- factor(dc$condition_measured, levels = c("not measured", "measured"))
  f2 <- fit(dc, ~ condition_measured)
  est[[paste(nm, "B1")]] <- levels_tab(fit(dc, ~ condition_measured - 1), nm, "B1. carotenoid: condition", "condition_measured", dc)
  tests[[paste(nm, "B1")]] <- data.frame(dataset = nm, test = "B1. carotenoid: condition", term = "measured minus not measured",
    k = nrow(dc), estimate = f2$b[2], lower = f2$ci.lb[2], upper = f2$ci.ub[2], p = f2$pval[2])
  cat(sprintf("  %-40s difference = %.3f [%.3f, %.3f], p = %.3f (k = %d; no sparrow effects)\n",
              "B1. carotenoid: condition measured", f2$b[2], f2$ci.lb[2], f2$ci.ub[2], f2$pval[2], nrow(dc)))
}

rnd <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], round, 3); rownames(x) <- NULL; x }
tt <- rnd(do.call(rbind, tests)); ee <- rnd(do.call(rbind, est))
write.csv(tt, file.path(OUT_DIR, "results_sparrow_hypothesis_tests.csv"), row.names = FALSE)
write.csv(ee, file.path(OUT_DIR, "results_sparrow_hypothesis_estimates.csv"), row.names = FALSE)
cat("\nTests\n"); print(tt)
cat("\nEstimates by level\n"); print(ee)
