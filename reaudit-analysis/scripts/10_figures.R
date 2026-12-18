# =============================================================================
# 10_figures.R
# Figures for the revised reply, rebuilt from the re-audited data in the same
# style as the 2024 paper.
#
#   Figure 2: effect size (Fisher's Z, 95% CI from SE_Z) for every effect,
#     grouped by taxonomic class in the 2024 species order; point color = color
#     class, point shape = plastic or not. Pooled estimates at the top:
#     MCMCglmm (triangle, 95% HPD) and metafor (diamond, 95% CI).
#     One figure per dataset; "main" is the paper's Figure 2.
#   Figure 3: contour-enhanced funnel plots of meta-analytic residuals with
#     trim-and-fill (main dataset):
#     A. metafor residuals on r (the residuals used for Egger's test in 06)
#     B. MCMCglmm residuals on Fisher's Z (the 2024 method)
#
# Run 01, 02 and 03 first. Set the R working directory to the root of the
# repository, then source("reaudit-analysis/scripts/10_figures.R").
# Writes PDF and PNG files to reaudit-analysis/figures/. Takes about a minute.
# =============================================================================

library(ape)
library(phytools)
library(metafor)
library(meta)
library(MCMCglmm)

TREE_FILE  <- "Excel Sheets/list.nwk"
ORDER_FILE <- "Excel Sheets/species_order.csv"   # 2024 species order and class labels
DATA_DIR   <- "reaudit-analysis/data"
ES_DIR     <- "reaudit-analysis/results/effect_sizes"
RES_DIR    <- "reaudit-analysis/results"
MODEL_DIR  <- "reaudit-analysis/results/models"
FIG_DIR    <- "reaudit-analysis/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

sets <- c("main", "main_plus_added", "main_no_domestic", "main_plus_added_no_domestic")

# --- species order and taxonomic class (from the 2024 figure file) -----------
ord <- read.csv(ORDER_FILE, stringsAsFactors = FALSE, check.names = FALSE)
cls <- ord[[5]]; cls[cls == ""] <- NA
# the 2024 file labels the last row of each class block, so fill upward
for (i in rev(seq_along(cls))[-1]) if (is.na(cls[i])) cls[i] <- cls[i + 1]
sp_order <- unique(ord$Species)
sp_class <- tapply(cls, ord$Species, function(x) x[1])
genus <- function(s) sub(" .*$", "", s)
place_species <- function(sp) {          # species missing from the 2024 order go
  if (sp %in% sp_order) return(match(sp, sp_order))   # next to a congener
  j <- which(genus(sp_order) == genus(sp))
  if (length(j)) max(j) + 0.5 else length(sp_order) + 1
}
class_of <- function(sp) {
  if (sp %in% names(sp_class)) return(unname(sp_class[sp]))
  j <- which(genus(names(sp_class)) == genus(sp))
  if (length(j)) unname(sp_class[j[1]]) else "Other"
}

# --- color class and plasticity for every row --------------------------------
read_src <- function(f) read.csv(file.path(DATA_DIR, f), check.names = FALSE,
                                 stringsAsFactors = FALSE, encoding = "UTF-8")
cols_needed <- c("Study", "Classification", "Eu_Pheomelanin", "Plasticity")
src <- rbind(cbind(read_src("corrected_dataset.csv")[, cols_needed], set = "main"),
             cbind(read_src("corrected_dataset_sensitivity_additions.csv")[, cols_needed], set = "added"))
src$color <- tolower(trimws(ifelse(src$Eu_Pheomelanin %in% c("N/A", "", NA),
                                   src$Classification, src$Eu_Pheomelanin)))
src$key <- paste(src$set, src$Study)

COLOR_PAL <- c(carotenoid = "darkorange", eumelanin = "black", pheomelanin = "tan4",
               structural = "violet", pteridine = "turquoise4", unknown = "slateblue4")
SHAPE <- c(Plastic = 15, No = 16)

res4 <- read.csv(file.path(RES_DIR, "results_four_datasets.csv"), stringsAsFactors = FALSE)

# --- Figure 2 ------------------------------------------------------------------
fig2 <- function(nm) {
  d <- read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")), stringsAsFactors = FALSE)
  i <- match(paste(d$set, d$Study), src$key)
  d$color <- src$color[i]; d$Plasticity <- trimws(src$Plasticity[i])
  d$class <- vapply(d$Species, class_of, "")
  d$sp_pos <- vapply(d$Species, place_species, 0)
  d <- d[order(d$sp_pos, d$Study), ]
  n <- nrow(d); y <- seq_len(n)
  lci <- d$Fisher_Z - 1.96 * d$SE_Z; uci <- d$Fisher_Z + 1.96 * d$SE_Z
  xr <- c(-4, 4)

  mc <- res4[res4$dataset == nm & grepl("MCMCglmm", res4$method), ]
  mf <- res4[res4$dataset == nm & grepl("metafor", res4$method), ]

  par(mar = c(4, 1, 1, 1))
  plot(NA, xlim = xr, ylim = c(0, n + 8), axes = FALSE, ann = FALSE)
  axis(1); title(xlab = "Fisher's Z")
  # alternating gray bands by taxonomic class
  runs <- rle(d$class); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  for (k in seq_along(runs$values)) {
    if (k %% 2 == 0) rect(xr[1], starts[k] - 0.5, xr[2], ends[k] + 0.5, col = adjustcolor("gray", 0.6), border = NA)
    text(xr[2] - 0.05, (starts[k] + ends[k]) / 2, runs$values[k], cex = 0.5, font = 2, adj = c(1, 0.5))
  }
  abline(v = 0)
  segments(pmax(lci, xr[1]), y, pmin(uci, xr[2]), y)
  points(d$Fisher_Z, y, pch = ifelse(is.na(SHAPE[d$Plasticity]), 16, SHAPE[d$Plasticity]),
         col = ifelse(is.na(COLOR_PAL[d$color]), "gray40", COLOR_PAL[d$color]), cex = 0.7)
  text(xr[1], y, d$Study, cex = 0.4, adj = c(0, 0.5))
  # pooled estimates (r converted to Fisher's Z for display)
  yt <- n + 3; ym <- n + 6
  segments(atanh(mc$lower), yt, atanh(mc$upper), yt); points(atanh(mc$r), yt, pch = 17)
  segments(atanh(mf$lower), ym, atanh(mf$upper), ym); points(atanh(mf$r), ym, pch = 18, cex = 1.3)
  text(xr[1], yt, "MCMCglmm (95% HPD)", cex = 0.5, font = 2, adj = c(0, 0.5))
  text(xr[1], ym, "metafor (95% CI)", cex = 0.5, font = 2, adj = c(0, 0.5))
  # legend
  legend(2.3, n * 0.55, bty = "n", cex = 0.5, title = "Color class",
         legend = c(names(COLOR_PAL)[names(COLOR_PAL) %in% d$color]),
         col = COLOR_PAL[names(COLOR_PAL) %in% d$color], pch = 15)
  legend(2.3, n * 0.35, bty = "n", cex = 0.5, title = "Plasticity",
         legend = c("Plastic", "Not plastic"), pch = c(15, 16))
}

for (nm in sets) {
  h <- 4 + nrow(read.csv(file.path(ES_DIR, paste0("es_", nm, ".csv")))) * 0.07
  pdf(file.path(FIG_DIR, paste0("figure2_effects_by_class_", nm, ".pdf")), width = 10, height = h)
  fig2(nm); dev.off()
  png(file.path(FIG_DIR, paste0("figure2_effects_by_class_", nm, ".png")), width = 10, height = h, units = "in", res = 300)
  fig2(nm); dev.off()
  tiff(file.path(FIG_DIR, paste0("figure2_effects_by_class_", nm, ".tif")), width = 10, height = h, units = "in", res = 300, compression = "lzw")
  fig2(nm); dev.off()
  cat("Figure 2 written for", nm, "\n")
}

# --- Figure 3: funnel plots (main dataset) ------------------------------------
d <- read.csv(file.path(ES_DIR, "es_main.csv"), stringsAsFactors = FALSE)
tree_all <- read.tree(TREE_FILE)
tree_all <- root(tree_all, "Phymactis_clematis")
tree_all <- force.ultrametric(tree_all)
tree_all$edge.length[tree_all$edge.length == 0] <- 0.000001
tree_all$tip.label <- gsub("_", " ", tree_all$tip.label)
for (sp in setdiff(unique(d$animal), tree_all$tip.label)) {
  mates <- tree_all$tip.label[genus(tree_all$tip.label) == genus(sp)]
  if (length(mates)) {
    w <- which(tree_all$tip.label == mates[1]); el <- tree_all$edge.length[which(tree_all$edge[, 2] == w)]
    tree_all <- bind.tip(tree_all, sp, edge.length = el / 2, where = w, position = el / 2)
  }
}
tree <- drop.tip(tree_all, setdiff(tree_all$tip.label, unique(d$animal)))
d$animal <- factor(d$animal); d$species_phylo <- d$animal
d$Authors <- factor(d$Authors); d$obs <- seq_len(nrow(d))
V  <- vcalc(vi = vi_r, cluster = Authors, obs = obs, data = d, rho = 0.5)
f0 <- rma.mv(rho_b, V, random = list(~ 1 | animal, ~ 1 | species_phylo, ~ 1 | Authors, ~ 1 | obs),
             R = list(species_phylo = vcv(tree, corr = TRUE)), data = d, method = "REML")
tfA <- trimfill(metagen(TE = as.numeric(residuals(f0)), seTE = sqrt(d$vi_r)))

m <- readRDS(file.path(MODEL_DIR, "mcmc_main_full.rds"))
tfB <- trimfill(metagen(TE = d$Fisher_Z - mean(m$Sol[, "(Intercept)"]), seTE = d$SE_Z))

fig3 <- function() {
  par(mfrow = c(1, 2))
  for (p in list(list(tf = tfA, lab = "A. metafor residuals (r)", xl = "Residual r"),
                 list(tf = tfB, lab = "B. MCMCglmm residuals (Fisher's Z)", xl = "Residual Fisher's Z"))) {
    funnel(p$tf, yaxis = "invse", xlab = p$xl, ylab = "Inverse SE", col = "black", pch = 16,
           level = 0.95, contour = c(0.9, 0.95, 0.99))
    title(main = p$lab, cex.main = 0.9, font.main = 1)
    legend("topleft", bty = "n", cex = 0.7, pch = c(16, 1),
           legend = c(paste0("Data points (k = ", p$tf$k - p$tf$k0, ")"),
                      paste0("Trim-and-fill points (", p$tf$k0, ")")))
  }
}
pdf(file.path(FIG_DIR, "figure3_funnel_main.pdf"), width = 12, height = 6); fig3(); dev.off()
png(file.path(FIG_DIR, "figure3_funnel_main.png"), width = 12, height = 6, units = "in", res = 300); fig3(); dev.off()
tiff(file.path(FIG_DIR, "figure3_funnel_main.tif"), width = 12, height = 6, units = "in", res = 300, compression = "lzw"); fig3(); dev.off()
cat("Figure 3 written. Trim-and-fill added:", tfA$k0, "(metafor r),", tfB$k0, "(MCMCglmm Fisher's Z)\n")
