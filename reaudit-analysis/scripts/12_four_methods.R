# =============================================================================
# 12_four_methods.R
# Four-method comparison on the main re-audited dataset (as in the first
# version of the reply): Fisher's Z or raw r, each in MCMCglmm or metafor.
#   1. pooled r, 95% interval, total I2
#   2. estimate by statistic type (source)
#   3. Egger's regression on meta-analytic residuals + trim-and-fill
#   4. sqrt(1/n) moderator (Nakagawa et al. 2022)
#
# Models: metafor with the 02 random-effects structure; MCMCglmm with the 2024
# model and priors. Raw r in MCMCglmm uses us(SE_r):units with SE_r = sqrt(vi_r).
# Reuses the saved Fisher's Z MCMCglmm models from 02 and 06; fits 4 new
# full-chain models (raw r: intercept, source, sqrt(1/n); Fisher's Z: source).
# About 1 to 2 hours. Run 01, 02 and 06 first. Set the R working directory to
# the root of the repository, then source("reaudit-analysis/scripts/12_four_methods.R").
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
CHAIN_LENGTH <- "full"
if (CHAIN_LENGTH == "short") { N_ITT <- 500000;  N_BURN <- 100000;  N_THIN <- 200
} else                       { N_ITT <- 5000000; N_BURN <- 2500000; N_THIN <- 1000 }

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

d <- read.csv(file.path(ES_DIR, "es_main.csv"), stringsAsFactors = FALSE)
for (sp in setdiff(unique(d$animal), tree_all$tip.label)) tree_all <- add_congener(tree_all, sp)
d <- d[d$animal %in% tree_all$tip.label, ]
tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
d$animal <- factor(d$animal); d$species_phylo <- d$animal
d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
d$SE_r <- sqrt(d$vi_r); d$vi_Z <- d$SE_Z^2
d$sqrt_inv_n <- sqrt(1 / d$Sample.Size)
d$stat <- factor(d$Stat.Test, levels = c("mean", "r", "F", "t", "X2"))
k <- nrow(d)

typ_var <- function(v) { w <- 1 / v; (k - 1) * sum(w) / (sum(w)^2 - sum(w^2)) }
pooled <- list(); source_out <- list(); egger_out <- list(); sqrtn_out <- list()

egger_tf <- function(res, se, label) {
  prec <- 1 / se
  eg <- summary(glm(I(res * prec) ~ prec, family = "gaussian"))$coefficients
  tf <- trimfill(metagen(TE = res, seTE = se))
  data.frame(method = label, egger_intercept = eg["(Intercept)", 1], egger_intercept_p = eg["(Intercept)", 4],
             egger_slope = eg["prec", 1], egger_slope_p = eg["prec", 4], trimfill_added = tf$k0)
}

# --- metafor: raw r and Fisher's Z -------------------------------------------
rl <- list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs)
RR <- list(species_phylo = vcv(tree, corr = TRUE))
for (sc in c("r", "Z")) {
  ycol <- if (sc == "r") "rho_b" else "Fisher_Z"; vcol <- if (sc == "r") "vi_r" else "vi_Z"
  d$y_use <- d[[ycol]]; d$v_use <- d[[vcol]]
  back <- if (sc == "r") identity else tanh
  label <- paste0(ifelse(sc == "r", "Raw r", "Fisher's Z"), " + metafor")
  V  <- vcalc(vi = v_use, cluster = Authors, obs = obs, data = d, rho = 0.5)
  f0 <- rma.mv(y_use, V, random = rl, R = RR, data = d, method = "REML")
  fs <- rma.mv(y_use, V, mods = ~ stat - 1, random = rl, R = RR, data = d, method = "REML")
  fn <- rma.mv(y_use, V, mods = ~ sqrt_inv_n, random = rl, R = RR, data = d, method = "REML")
  pooled[[label]] <- data.frame(method = label, r = back(f0$b[1]), lower = back(f0$ci.lb), upper = back(f0$ci.ub),
    I2_total = 100 * sum(f0$sigma2) / (sum(f0$sigma2) + typ_var(d$v_use)))
  cf <- coef(summary(fs))
  source_out[[label]] <- data.frame(method = label, statistic = sub("^stat", "", rownames(cf)),
    r = back(cf$estimate), lower = back(cf$ci.lb), upper = back(cf$ci.ub), p = cf$pval)
  egger_out[[label]] <- egger_tf(as.numeric(residuals(f0)), sqrt(d$v_use), label)
  cn <- coef(summary(fn))
  sqrtn_out[[label]] <- data.frame(method = label, term = c("intercept", "sqrt(1/n)"),
    estimate = cn$estimate, lower = cn$ci.lb, upper = cn$ci.ub, p = cn$pval)
  cat(label, "done\n")
}

# --- MCMCglmm: Fisher's Z (saved 02 and 06 models + new source model) and raw r
fit <- function(fixed, se_col, tag) {
  f <- file.path(MODEL_DIR, paste0("mcmc_", tag, "_main_", CHAIN_LENGTH, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  dd <- d; dd$SE_use <- dd[[se_col]]
  set.seed(2026)
  m <- MCMCglmm(fixed, random = ~ animal + Authors + us(SE_use):units, data = dd,
                pedigree = tree, prior = prior.ex, nitt = N_ITT, thin = N_THIN,
                burnin = N_BURN, verbose = FALSE)
  saveRDS(m, f); m
}
mc_list <- list(
  "Fisher's Z + MCMCglmm" = list(
    int = readRDS(file.path(MODEL_DIR, paste0("mcmc_main_", CHAIN_LENGTH, ".rds"))),
    src = fit(Fisher_Z ~ stat - 1, "SE_Z", "fourmethods_Z_source"),
    sqn = readRDS(file.path(MODEL_DIR, paste0("mcmc_sqrt_inv_n_main_", CHAIN_LENGTH, ".rds"))),
    y = "Fisher_Z", se = "SE_Z", vi = "vi_Z", back = tanh),
  "Raw r + MCMCglmm" = list(
    int = fit(rho_b ~ 1, "SE_r", "fourmethods_r_intercept"),
    src = fit(rho_b ~ stat - 1, "SE_r", "fourmethods_r_source"),
    sqn = fit(rho_b ~ sqrt_inv_n, "SE_r", "fourmethods_r_sqrtn"),
    y = "rho_b", se = "SE_r", vi = "vi_r", back = identity))
pval <- function(z) 2 * min(mean(z > 0), mean(z < 0))
for (label in names(mc_list)) {
  L <- mc_list[[label]]
  z <- as.numeric(L$int$Sol[, 1]); h <- HPDinterval(mcmc(z))
  vc <- L$int$VCV; het <- vc[, "animal"] + vc[, "Authors"] + vc[, "units"]
  pooled[[label]] <- data.frame(method = label, r = L$back(mean(z)), lower = L$back(h[1]), upper = L$back(h[2]),
    I2_total = mean(100 * het / (het + typ_var(d[[L$vi]]))))
  s <- L$src$Sol; hs <- HPDinterval(s)
  source_out[[label]] <- data.frame(method = label, statistic = sub("^stat", "", colnames(s)),
    r = L$back(colMeans(s)), lower = L$back(hs[, 1]), upper = L$back(hs[, 2]), p = apply(s, 2, pval))
  egger_out[[label]] <- egger_tf(d[[L$y]] - mean(z), d[[L$se]], label)
  q <- L$sqn$Sol; hq <- HPDinterval(q)
  sqrtn_out[[label]] <- data.frame(method = label, term = c("intercept", "sqrt(1/n)"),
    estimate = colMeans(q), lower = hq[, 1], upper = hq[, 2], p = apply(q, 2, pval))
  cat(label, "done\n")
}

out <- function(lst, file, cols) {
  x <- do.call(rbind, lst); rownames(x) <- NULL
  x[cols] <- lapply(x[cols], function(v) signif(v, 3))
  write.csv(x, file.path(OUT_DIR, file), row.names = FALSE); print(x); x
}
cat("\nPooled\n");          out(pooled,     "results_four_methods_pooled.csv",  c("r", "lower", "upper", "I2_total"))
cat("\nBy statistic\n");    out(source_out, "results_four_methods_source.csv",  c("r", "lower", "upper", "p"))
cat("\nEgger + trim-fill\n"); out(egger_out, "results_four_methods_egger.csv", c("egger_intercept", "egger_intercept_p", "egger_slope", "egger_slope_p"))
cat("\nsqrt(1/n)\n");       out(sqrtn_out,  "results_four_methods_sqrtn.csv",   c("estimate", "lower", "upper", "p"))
