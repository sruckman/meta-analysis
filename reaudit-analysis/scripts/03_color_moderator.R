# =============================================================================
# 03_color_moderator.R
# Does the color mechanism explain the effect? Same moderator as the original
# paper's class model (Eu_Pheomelanin: eumelanin, pheomelanin, carotenoid,
# structural, unknown; N/A replaced by Classification, as in the original).
#
# For each of the four datasets:
#   A. metafor rma.mv on r: one estimate per color class, plus an omnibus test
#      of whether the classes differ (QM test)
#   B. MCMCglmm on Fisher's Z: Fisher_Z ~ Eu_Pheomelanin - 1 (original class model)
#
# Run 01_effect_sizes.R first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/03_color_moderator.R").
# Can run in a second R session while 02 is still running.
# =============================================================================

library(ape)
library(phytools)
library(metafor)
library(MCMCglmm)

TREE_FILE    <- "Excel Sheets/list.nwk"
ES_DIR       <- "reaudit-analysis/results/effect_sizes"
DATA_DIR     <- "reaudit-analysis/data"
OUT_DIR      <- "reaudit-analysis/results"
MODEL_DIR    <- "reaudit-analysis/results/models"
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)
RUN_MCMC     <- TRUE
CHAIN_LENGTH <- "full"   # "full" for the paper (hours); "short" to check

if (CHAIN_LENGTH == "short") {
  N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else {
  N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000
}

# --- color class for every row (from the corrected data files) ---------------
read_src <- function(f) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
src <- rbind(
  cbind(read_src(file.path(DATA_DIR, "corrected_dataset.csv"))[, c("Study", "Classification", "Eu_Pheomelanin")], set = "main"),
  cbind(read_src(file.path(DATA_DIR, "corrected_dataset_sensitivity_additions.csv"))[, c("Study", "Classification", "Eu_Pheomelanin")], set = "added"))
src$Eu_Pheomelanin <- trimws(ifelse(src$Eu_Pheomelanin %in% c("N/A", "", NA), src$Classification, src$Eu_Pheomelanin))
src$Eu_Pheomelanin <- tolower(trimws(src$Eu_Pheomelanin))
src$key <- paste(src$set, src$Study)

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
out <- list(); omni <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  d$color <- src$Eu_Pheomelanin[match(paste(d$set, d$Study), src$key)]
  if (any(is.na(d$color))) cat("  WARNING:", sum(is.na(d$color)), "rows with no color class\n")
  d$color <- factor(d$color)
  d$StudyID <- sub(" - .*$", "", d$Study); d$obs <- seq_len(nrow(d))
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$animal <- factor(d$animal); d$Authors <- factor(d$Authors); d$species_phylo <- d$animal
  cat("  rows per color class:\n"); print(table(d$color))

  # A. metafor: class means (no intercept) and omnibus test (with intercept)
  V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(tree, corr = TRUE))
  f_means <- rma.mv(rho_b, V, mods = ~ color - 1, random = rl, R = RR, data = d, method = "REML")
  f_test  <- rma.mv(rho_b, V, mods = ~ color,     random = rl, R = RR, data = d, method = "REML")
  cf <- coef(summary(f_means))
  out[[paste(nm, "metafor")]] <- data.frame(dataset = nm, method = "metafor (r)",
    color = sub("^color", "", rownames(cf)), k = as.integer(table(d$color)[sub("^color", "", rownames(cf))]),
    r = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
  omni[[nm]] <- data.frame(dataset = nm, QM = f_test$QM, df = f_test$QMdf[1], p = f_test$QMp)
  cat(sprintf("  metafor: do color classes differ? QM = %.2f, df = %d, p = %.3f\n",
              f_test$QM, f_test$QMdf[1], f_test$QMp))

  # B. MCMCglmm: original class model
  if (RUN_MCMC) {
    set.seed(2026)
    mod <- MCMCglmm(Fisher_Z ~ color - 1, random = ~ animal + Authors + us(SE_Z):units,
                    data = d, pedigree = tree, prior = prior.ex,
                    nitt = N_ITT, thin = N_THIN, burnin = N_BURN, verbose = FALSE)
    sol <- mod$Sol[, grep("^color", colnames(mod$Sol)), drop = FALSE]
    hpd <- HPDinterval(sol)
    out[[paste(nm, "MCMCglmm")]] <- data.frame(dataset = nm,
      method = paste0("MCMCglmm (Fisher Z, ", CHAIN_LENGTH, ")"),
      color = sub("^color", "", colnames(sol)), k = as.integer(table(d$color)[sub("^color", "", colnames(sol))]),
      r = tanh(colMeans(sol)), lower = tanh(hpd[, 1]), upper = tanh(hpd[, 2]),
      p = apply(sol, 2, function(z) 2 * min(mean(z > 0), mean(z < 0))))
    saveRDS(mod, file.path(MODEL_DIR, paste0("mcmc_color_", nm, "_", CHAIN_LENGTH, ".rds")))
  }
}

res <- do.call(rbind, out); rownames(res) <- NULL
res[, c("r","lower","upper","p")] <- round(res[, c("r","lower","upper","p")], 3)
om <- do.call(rbind, omni); rownames(om) <- NULL; om[, c("QM","p")] <- round(om[, c("QM","p")], 3)
write.csv(res, file.path(OUT_DIR, "results_color_by_class.csv"), row.names = FALSE)
write.csv(om,  file.path(OUT_DIR, "results_color_omnibus.csv"), row.names = FALSE)
cat("\nDo color classes differ? (metafor omnibus test)\n"); print(om)
cat("\nEstimate per color class\n"); print(res)
