# =============================================================================
# 14_sparrow_sensitivity.R
# Sensitivity analysis: add the published house sparrow studies from
# Sanchez-Tojar et al. (2018, eLife 7:e37385) that our search did not retrieve.
#
# Source: their Meta1.csv (OSF https://osf.io/cwkxb/), the "published 1" set:
# effect sizes as calculated from the statistics reported in each published
# paper (20 effects from 12 papers; Andersson & Ahlund 1991 reported no usable
# estimate and is not in this set). Their r, Zr and VZr are used as given.
# Outcome in all rows is dominance rank vs bib size (males).
#
# Two new datasets, metafor then MCMCglmm full chain (same models as 02_run_models.R):
#   main_plus_sparrows             = main (138) + 20 sparrow effects
#   main_plus_added_plus_sparrows  = main + 101 added + 20 sparrow effects
# Also fits the sparrow effects alone (study random effect only) for reference.
#
# Run 01_effect_sizes.R first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/14_sparrow_sensitivity.R").
# =============================================================================

library(ape)
library(phytools)
library(metafor)

TREE_FILE <- "Excel Sheets/list.nwk"
ES_DIR    <- "reaudit-analysis/results/effect_sizes"
ST_FILE   <- "reaudit-analysis/data/sanchez-tojar2018/Meta1.csv"
OUT_DIR   <- "reaudit-analysis/results"

# --- sparrow effects in our format ---------------------------------------------
st <- read.csv(ST_FILE, stringsAsFactors = FALSE)
st$r <- as.numeric(st$r); st$N <- as.numeric(st$N)
st$idx <- ave(seq_len(nrow(st)), st$paperID, FUN = seq_along)
sparrow <- data.frame(
  Study            = paste0(st$paperID, " (via Sanchez-Tojar 2018) - ", st$idx),
  Authors          = paste0(st$paperID, " (via Sanchez-Tojar 2018)"),
  Publication.Year = st$year,
  Species          = "Passer domesticus",
  animal           = "Passer domesticus",
  Classification   = "melanocortin",
  Stat.Test        = st$typeofestimate,
  Sample.Size      = st$N,
  direction        = ifelse(st$r < 0, "-", "+"),
  rho              = st$r,
  rho_b            = pmin(pmax(st$r, -0.99), 0.99),
  vi_r             = (1 - pmin(pmax(st$r, -0.99), 0.99)^2)^2 / (st$N - 1),
  Fisher_Z         = st$Zr,
  SE_Z             = sqrt(st$VZr),
  rho_method       = "Sanchez-Tojar 2018 Meta1 (published estimates)",
  domestic_or_nonvisual = FALSE,
  set              = "sparrow_ST2018",
  status           = "added (sparrow sensitivity only)",
  effect_id        = st$study,
  stringsAsFactors = FALSE)
write.csv(sparrow, file.path(ES_DIR, "es_sparrow_ST2018.csv"), row.names = FALSE)

main  <- read.csv(file.path(ES_DIR, "es_main.csv"), stringsAsFactors = FALSE)
mpa   <- read.csv(file.path(ES_DIR, "es_main_plus_added.csv"), stringsAsFactors = FALSE)
datasets <- list(
  main                          = main,
  main_plus_sparrows            = rbind(main, sparrow[, names(main)]),
  main_plus_added               = mpa,
  main_plus_added_plus_sparrows = rbind(mpa, sparrow[, names(mpa)]))
for (nm in c("main_plus_sparrows", "main_plus_added_plus_sparrows"))
  write.csv(datasets[[nm]], file.path(ES_DIR, paste0("es_", nm, ".csv")), row.names = FALSE)

# --- phylogeny (same processing as 02) ------------------------------------------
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

fit_metafor <- function(d, nm) {
  d$StudyID <- sub(" - [^-]*$", "", d$Study)
  d$obs <- seq_len(nrow(d))
  for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
  d <- d[d$animal %in% tree_all$tip.label, ]
  tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
  d$species_phylo <- d$animal
  V <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
  fit <- rma.mv(rho_b, V, random = list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs),
                R = list(species_phylo = vcv(tree, corr = TRUE)), data = d, method = "REML")
  pr <- predict(fit)
  k <- nrow(d); wi <- 1 / d$vi_r
  s2_typ <- (k - 1) * sum(wi) / (sum(wi)^2 - sum(wi^2))
  I2 <- 100 * sum(fit$sigma2) / (sum(fit$sigma2) + s2_typ)
  data.frame(dataset = nm, method = "metafor rma.mv (r, phylo)", k = k,
             studies = length(unique(d$StudyID)), species = length(unique(d$animal)),
             r = pr$pred, lower = pr$ci.lb, upper = pr$ci.ub, p = fit$pval,
             PI_lower = pr$pi.lb, PI_upper = pr$pi.ub, I2_total = I2)
}

res <- do.call(rbind, lapply(names(datasets), function(nm) fit_metafor(datasets[[nm]], nm)))

# sparrow effects alone (one species: study + effect random effects only)
sparrow$obs <- seq_len(nrow(sparrow))
Vs <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = sparrow, rho = 0.5)
fs <- rma.mv(rho_b, Vs, random = list(~ 1 | Authors, ~ 1 | obs), data = sparrow, method = "REML")
ps <- predict(fs)
res <- rbind(res, data.frame(dataset = "sparrows_only", method = "metafor rma.mv (r, study + effect)",
                             k = nrow(sparrow), studies = length(unique(sparrow$Authors)), species = 1,
                             r = ps$pred, lower = ps$ci.lb, upper = ps$ci.ub, p = fs$pval,
                             PI_lower = ps$pi.lb, PI_upper = ps$pi.ub, I2_total = NA))

res$P_r_gt_0 <- NA; res$ESS <- NA
num_cols <- c("r", "lower", "upper", "p", "PI_lower", "PI_upper", "I2_total")
res[, num_cols] <- round(res[, num_cols], 3)
write.csv(res, file.path(OUT_DIR, "results_sparrow_sensitivity.csv"), row.names = FALSE)
cat("\n==== metafor results (saved; MCMCglmm runs next) ====\n")
print(res)

# --- MCMCglmm, Fisher's Z (same model, priors and chain as 02_run_models.R) -----
# Full chain: 5,000,000 iterations, 2,500,000 burn-in, thin 1000 (~1-2 h per model).
# metafor results above are already saved if this is stopped early.
RUN_MCMC     <- TRUE
CHAIN_LENGTH <- "full"   # "short" to check the script in minutes
if (CHAIN_LENGTH == "short") {
  N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else {
  N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000
}
MODEL_DIR <- "reaudit-analysis/results/models"
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)

prior.ex <- list(
  G = list(G1 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G2 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5),
           G3 = list(V = 1, nu = 0.02, alpha.mu = 0.4, alpha.V = 0.5)),
  R = list(V = 1, nu = 0.02))

if (RUN_MCMC) {
  library(MCMCglmm)
  mres <- list()
  for (nm in c("main_plus_sparrows", "main_plus_added_plus_sparrows")) {
    cat("\n==== MCMCglmm:", nm, "(", CHAIN_LENGTH, "chain ) started", format(Sys.time()), "====\n")
    d <- datasets[[nm]]
    d$StudyID <- sub(" - [^-]*$", "", d$Study)
    for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
    d <- d[d$animal %in% tree_all$tip.label, ]
    tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
    d$animal  <- factor(d$animal)
    d$Authors <- factor(d$Authors)
    set.seed(2026)
    mod <- MCMCglmm(Fisher_Z ~ 1, random = ~ animal + Authors + us(SE_Z):units,
                    data = d, pedigree = tree, prior = prior.ex,
                    nitt = N_ITT, thin = N_THIN, burnin = N_BURN, verbose = FALSE)
    saveRDS(mod, file.path(MODEL_DIR, paste0("mcmc_", nm, "_", CHAIN_LENGTH, ".rds")))
    z <- as.numeric(mod$Sol[, "(Intercept)"]); hpd <- HPDinterval(mcmc(z))
    ess <- round(as.numeric(effectiveSize(mod$Sol[, "(Intercept)"])))
    mres[[nm]] <- data.frame(
      dataset = nm, method = paste0("MCMCglmm (Fisher Z, ", CHAIN_LENGTH, " chain)"), k = nrow(d),
      studies = length(unique(d$StudyID)), species = length(unique(d$animal)),
      r = tanh(mean(z)), lower = tanh(hpd[1]), upper = tanh(hpd[2]), p = NA,
      PI_lower = NA, PI_upper = NA, I2_total = NA, P_r_gt_0 = mean(z > 0), ESS = ess)
    cat(sprintf("  r = %.3f [%.3f, %.3f], P(r>0) = %.3f, ESS = %d, finished %s\n",
                tanh(mean(z)), tanh(hpd[1]), tanh(hpd[2]), mean(z > 0), ess, format(Sys.time())))
    # save after each model so a stopped run keeps what finished
    out <- rbind(res, do.call(rbind, mres)); rownames(out) <- NULL
    out[, c(num_cols, "P_r_gt_0")] <- round(out[, c(num_cols, "P_r_gt_0")], 3)
    write.csv(out, file.path(OUT_DIR, "results_sparrow_sensitivity.csv"), row.names = FALSE)
  }
  cat("\n==== ALL DONE", format(Sys.time()), "====\n")
  print(read.csv(file.path(OUT_DIR, "results_sparrow_sensitivity.csv")))
}
