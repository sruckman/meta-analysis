# =============================================================================
# 07_moderators_subsets.R
# Reruns the 2024 moderator and subset analyses on the re-audited data.
#
#   A. Single moderators, one at a time (as in 2024): type of aggression, sex,
#      plasticity, location (field, captivity, lab, domestic), season, age,
#      vertebrate vs invertebrate, observational vs experimental, whether social
#      rank was controlled, whether condition was measured, whether age was
#      controlled, and color class with unknown recoded as eumelanin.
#      Social rank, condition and age are coded controlled vs uncontrolled,
#      the same split the 2024 subsets used. Geographic location is not rerun:
#      it has about 70 levels, nearly one per study.
#   B. Subsets (as in 2024): only studies that controlled for social rank; that
#      measured condition; both; that controlled for age; all three. Each subset
#      gets a pooled estimate and a color-class test.
#
# metafor (r) for all four datasets: minutes.
# MCMCglmm (Fisher's Z, 2024 model) for the main dataset only, with DIC
# compared to the random-effects-only model as in 2024. 22 full-chain models:
# roughly 8 to 10 hours. Set RUN_MCMC <- FALSE to run metafor only.
#
# Run 01 and 02 first (02 saves the random-effects-only model used for DIC).
# Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/07_moderators_subsets.R").
# =============================================================================

library(ape)
library(phytools)
library(metafor)
library(MCMCglmm)

TREE_FILE    <- "Excel Sheets/list.nwk"
ORIG_FILE    <- "Excel Sheets/meta_complete_data2.csv"   # source of Age_Controlled
DATA_DIR     <- "reaudit-analysis/data"
ES_DIR       <- "reaudit-analysis/results/effect_sizes"
OUT_DIR      <- "reaudit-analysis/results"
MODEL_DIR    <- "reaudit-analysis/results/models"
RUN_MCMC     <- TRUE
CHAIN_LENGTH <- "full"   # "full" for the paper (hours); "short" to check
RERUN_ONLY   <- NULL     # e.g. c("Sex"): rerun only these moderators (no subsets)
                         # and replace their rows in the saved results files
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)

if (CHAIN_LENGTH == "short") {
  N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else {
  N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000
}

# --- moderators for every row ------------------------------------------------
read_src <- function(f) read.csv(file.path(DATA_DIR, f), check.names = FALSE,
                                 stringsAsFactors = FALSE, encoding = "UTF-8")
mod_cols <- c("Study", "Classification", "Eu_Pheomelanin", "Social_Rank_Controlled",
              "Condition", "Age", "Sex", "Location", "Season", "Plasticity",
              "Aggression", "Obs_vs_Exp", "Vert_Invert")
src <- rbind(cbind(read_src("corrected_dataset.csv")[, mod_cols], set = "main"),
             cbind(read_src("corrected_dataset_sensitivity_additions.csv")[, mod_cols], set = "added"))
src$key <- paste(src$set, src$Study)

# Age_Controlled is only in the original file; it is constant within a study
study_id <- function(s) sub(" - [^ ]+$", "", s)
orig <- read.csv(ORIG_FILE, stringsAsFactors = FALSE)
age_map <- tapply(orig$Age_Controlled, study_id(orig$Study), function(x) x[1])
src$Age_Controlled <- unname(age_map[study_id(src$Study)])

src$color <- tolower(trimws(ifelse(src$Eu_Pheomelanin %in% c("N/A", "", NA),
                                   src$Classification, src$Eu_Pheomelanin)))
src$color_unknown_as_eumelanin <- ifelse(src$color == "unknown", "eumelanin", src$color)
src$rank_controlled    <- ifelse(trimws(src$Social_Rank_Controlled) == "uncontrolled", "uncontrolled", "controlled")
src$condition_measured <- ifelse(trimws(src$Condition) == "None measured", "not measured", "measured")
src$age_controlled     <- ifelse(trimws(src$Age_Controlled) == "uncontrolled", "uncontrolled", "controlled")

MODERATORS <- c("Aggression", "Sex", "Plasticity", "Location", "Season", "Age",
                "Vert_Invert", "Obs_vs_Exp", "rank_controlled", "condition_measured",
                "age_controlled", "color_unknown_as_eumelanin")
SUBSETS <- list(
  "social rank controlled"            = function(d) d$rank_controlled == "controlled",
  "condition measured"                = function(d) d$condition_measured == "measured",
  "rank controlled and condition"     = function(d) d$rank_controlled == "controlled" & d$condition_measured == "measured",
  "age controlled"                    = function(d) d$age_controlled == "controlled",
  "rank, condition and age"           = function(d) d$rank_controlled == "controlled" & d$condition_measured == "measured" & d$age_controlled == "controlled")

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
prune <- function(d) drop.tip(tree_all, setdiff(tree_all$tip.label, unique(as.character(d$animal))))

prior.ex <- list(
  G = list(G1 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G2 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G3 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5)),
  R = list(V = 1, nu = 0.02))

fit_rma <- function(d, mods = NULL) {
  d$animal <- factor(d$animal); d$species_phylo <- d$animal
  d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
  V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
  RR <- list(species_phylo = vcv(prune(d), corr = TRUE))
  if (is.null(mods)) rma.mv(rho_b, V, random = rl, R = RR, data = d, method = "REML")
  else rma.mv(rho_b, V, mods = mods, random = rl, R = RR, data = d, method = "REML")
}
fit_mcmc <- function(d, fixed, tag) {
  d$animal <- factor(d$animal); d$Authors <- factor(d$Authors)
  set.seed(2026)
  m <- MCMCglmm(fixed, random = ~ animal + Authors + us(SE_Z):units,
                data = d, pedigree = prune(d), prior = prior.ex,
                nitt = N_ITT, thin = N_THIN, burnin = N_BURN, verbose = FALSE)
  saveRDS(m, file.path(MODEL_DIR, paste0("mcmc_", tag, "_main_", CHAIN_LENGTH, ".rds")))
  m
}
mcmc_rows <- function(m, label, kind, k, dic_null) {
  hpd <- HPDinterval(m$Sol)
  data.frame(analysis = label, kind = kind, term = colnames(m$Sol), k = k,
             r = tanh(colMeans(m$Sol)), lower = tanh(hpd[, 1]), upper = tanh(hpd[, 2]),
             P_positive = apply(m$Sol, 2, function(z) mean(z > 0)),
             DIC = m$DIC, delta_DIC_vs_random_only = m$DIC - dic_null)
}

MOD_RUN <- if (is.null(RERUN_ONLY)) MODERATORS else RERUN_ONLY

# write results; with RERUN_ONLY, replace just those moderators' rows in the saved file
save_merged <- function(new, file, col) {
  path <- file.path(OUT_DIR, file)
  if (!is.null(RERUN_ONLY) && file.exists(path)) {
    old <- read.csv(path, stringsAsFactors = FALSE)
    new <- rbind(old[!old[[col]] %in% RERUN_ONLY, ], new[, names(old)])
    ord <- order(match(new[[col]], c(MODERATORS, names(SUBSETS))))
    if ("dataset" %in% names(new)) ord <- order(match(new$dataset, sets), match(new[[col]], c(MODERATORS, names(SUBSETS))))
    new <- new[ord, ]; rownames(new) <- NULL
  }
  write.csv(new, path, row.names = FALSE)
  new
}

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")
omni <- list(); levels_out <- list(); subs_out <- list(); mcmc_out <- list()

for (nm in sets) {
  cat("\n==== ", nm, " ====\n")
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  idx <- match(paste(d$set, d$Study), src$key)
  if (any(is.na(idx))) cat("  WARNING:", sum(is.na(idx)), "rows not matched to moderators\n")
  d <- cbind(d, src[idx, c(MODERATORS, "color")])

  # A. single moderators
  for (mv in MOD_RUN) {
    dd <- d[!is.na(d[[mv]]) & trimws(d[[mv]]) != "", ]
    dd[[mv]] <- factor(trimws(dd[[mv]]))
    if (nlevels(dd[[mv]]) < 2) { cat("  ", mv, ": only one level, skipped\n"); next }
    f_test  <- fit_rma(dd, mods = as.formula(paste("~", mv)))
    f_means <- fit_rma(dd, mods = as.formula(paste("~", mv, "- 1")))
    cf <- coef(summary(f_means)); lv <- sub(paste0("^", mv), "", rownames(cf))
    omni[[paste(nm, mv)]] <- data.frame(dataset = nm, moderator = mv, k = nrow(dd),
      levels = nlevels(dd[[mv]]), QM = f_test$QM, df = f_test$QMdf[1], p = f_test$QMp)
    levels_out[[paste(nm, mv)]] <- data.frame(dataset = nm, moderator = mv, level = lv,
      k = as.integer(table(dd[[mv]])[lv]), r = cf$estimate, lower = cf$ci.lb, upper = cf$ci.ub, p = cf$pval)
    cat(sprintf("  %-28s QM = %6.2f, df = %d, p = %.3f\n", mv, f_test$QM, f_test$QMdf[1], f_test$QMp))
  }

  # B. subsets: pooled estimate and color-class test
  if (is.null(RERUN_ONLY)) for (sb in names(SUBSETS)) {
    keep <- SUBSETS[[sb]](d); keep[is.na(keep)] <- FALSE
    dd <- d[keep, ]; dd$color <- factor(dd$color)
    f0 <- fit_rma(dd)
    qm <- if (nlevels(dd$color) > 1) fit_rma(dd, mods = ~ color) else NULL
    subs_out[[paste(nm, sb)]] <- data.frame(dataset = nm, subset = sb, k = nrow(dd),
      studies = length(unique(study_id(dd$Study))), r = f0$b[1], lower = f0$ci.lb, upper = f0$ci.ub,
      p = f0$pval, color_QM = if (is.null(qm)) NA else qm$QM,
      color_df = if (is.null(qm)) NA else qm$QMdf[1], color_p = if (is.null(qm)) NA else qm$QMp)
    cat(sprintf("  subset %-30s k = %3d, r = %.3f [%.3f, %.3f]\n", sb, nrow(dd), f0$b[1], f0$ci.lb, f0$ci.ub))
  }

  if (nm == "main") d_main <- d
}

# --- metafor results first, so an error shows up in minutes, not hours -------
rnd <- function(x, cols) { x[, cols] <- round(x[, cols], 3); rownames(x) <- NULL; x }
om <- rnd(do.call(rbind, omni), c("QM", "p"))
lv <- rnd(do.call(rbind, levels_out), c("r", "lower", "upper", "p"))
if (is.null(RERUN_ONLY)) sb <- rnd(do.call(rbind, subs_out), c("r", "lower", "upper", "p", "color_QM", "color_p"))
om <- save_merged(om, "results_moderators_omnibus.csv", "moderator")
lv <- save_merged(lv, "results_moderators_by_level.csv", "moderator")
if (is.null(RERUN_ONLY)) write.csv(sb, file.path(OUT_DIR, "results_subsets.csv"), row.names = FALSE)
cat("\nDoes each moderator explain variation? (metafor omnibus test)\n"); print(om)
if (is.null(RERUN_ONLY)) { cat("\nSubsets\n"); print(sb) }

# C. MCMCglmm, main dataset only (the long part)
d <- d_main
if (RUN_MCMC) {
    null_file <- file.path(MODEL_DIR, paste0("mcmc_main_", CHAIN_LENGTH, ".rds"))
    dic_null <- if (file.exists(null_file)) readRDS(null_file)$DIC else NA
    if (is.na(dic_null)) cat("  NOTE: random-effects-only model not found; delta DIC left blank\n")
    for (mv in MOD_RUN) {
      dd <- d[!is.na(d[[mv]]) & trimws(d[[mv]]) != "", ]
      dd[[mv]] <- factor(trimws(dd[[mv]]))
      if (nlevels(dd[[mv]]) < 2) next
      m <- fit_mcmc(dd, as.formula(paste("Fisher_Z ~", mv, "- 1")), paste0("mod_", mv))
      # DIC is only comparable when the model uses the same rows as the null model
      mcmc_out[[mv]] <- mcmc_rows(m, mv, "moderator", nrow(dd), if (nrow(dd) == nrow(d)) dic_null else NA)
      cat(sprintf("  MCMCglmm %-28s DIC = %.1f\n", mv, m$DIC))
    }
    if (is.null(RERUN_ONLY)) for (sbn in names(SUBSETS)) {
      keep <- SUBSETS[[sbn]](d); keep[is.na(keep)] <- FALSE
      dd <- d[keep, ]; dd$color <- factor(dd$color)
      tag <- gsub("[^a-z]+", "_", sbn)
      m0 <- fit_mcmc(dd, Fisher_Z ~ 1, paste0("subset_", tag))
      mcmc_out[[paste(sbn, "pooled")]] <- mcmc_rows(m0, sbn, "subset pooled", nrow(dd), NA)
      if (nlevels(dd$color) > 1) {
        mc <- fit_mcmc(dd, Fisher_Z ~ color - 1, paste0("subset_", tag, "_color"))
        mcmc_out[[paste(sbn, "color")]] <- mcmc_rows(mc, sbn, "subset color", nrow(dd), m0$DIC)
      }
      cat(sprintf("  MCMCglmm subset %-30s r = %.3f\n", sbn, tanh(mean(m0$Sol[, 1]))))
    }
}

if (length(mcmc_out)) {
  mo <- rnd(do.call(rbind, mcmc_out), c("r", "lower", "upper", "P_positive", "DIC", "delta_DIC_vs_random_only"))
  mo <- save_merged(mo, "results_moderators_subsets_mcmc.csv", "analysis")
  cat("\nMCMCglmm (main dataset)\n"); print(mo)
}
