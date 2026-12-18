# =============================================================================
# 11_summary_figure.R
# One forest plot comparing every pooled estimate:
#   - Ruckman et al. (2024), as published
#   - Sanchez-Tojar and D'Amelio (2026), as published: corrected effect-size
#     calculations (k = 169) and after their 15% extraction validation (k = 147)
#   - this re-audit: four datasets x two methods (from results_four_datasets.csv),
#     plus the house sparrow sensitivity datasets if 14 has been run
# All on the r scale with 95% CI or HPD interval.
#
# Published values are typed in below with their sources. Run 02 first.
# Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/11_summary_figure.R").
# =============================================================================

RES_DIR <- "reaudit-analysis/results"
FIG_DIR <- "reaudit-analysis/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

published <- data.frame(
  group = c("Ruckman et al. 2024", "Sánchez-Tójar & D'Amelio 2026", "Sánchez-Tójar & D'Amelio 2026"),
  label = c("Original (MCMCglmm), k = 169",
            "Corrected calculations (metafor), k = 169",
            "After 15% validation (metafor), k = 147"),
  r     = c(0.243, 0.218, 0.191),    # 2024 Results 3.1; critique Results 3.3 and 3.6
  lower = c(0.044, 0.078, 0.057),
  upper = c(0.444, 0.359, 0.324))

res <- read.csv(file.path(RES_DIR, "results_four_datasets.csv"), stringsAsFactors = FALSE)
nice <- c(main = "Main", main_plus_added = "Main + added",
          main_no_domestic = "Main, no domesticated/non-visual",
          main_plus_added_no_domestic = "Main + added, no domesticated/non-visual")
res$method_short <- ifelse(grepl("metafor", res$method), "metafor", "MCMCglmm")
ours <- data.frame(group = "This re-audit",
                   label = paste0(nice[res$dataset], " (", res$method_short, "), k = ", res$k),
                   r = res$r, lower = res$lower, upper = res$upper)

# sparrow sensitivity (14_sparrow_sensitivity.R): main and main + added with the
# 20 published house sparrow effects from Sanchez-Tojar et al. (2018). Added only
# if script 14 has been run; rows for datasets already shown above are skipped.
sp_file <- file.path(RES_DIR, "results_sparrow_sensitivity.csv")
if (file.exists(sp_file)) {
  sp <- read.csv(sp_file, stringsAsFactors = FALSE)
  sp <- sp[sp$dataset %in% c("main_plus_sparrows", "main_plus_added_plus_sparrows"), ]
  # same order as above: each dataset, metafor then MCMCglmm
  sp <- sp[order(match(sp$dataset, c("main_plus_sparrows", "main_plus_added_plus_sparrows")),
                 !grepl("metafor", sp$method)), ]
  sp_nice <- c(main_plus_sparrows = "Main + house sparrows",
               main_plus_added_plus_sparrows = "Main + added + house sparrows")
  sp_method <- ifelse(grepl("metafor", sp$method), "metafor", "MCMCglmm")
  ours <- rbind(ours, data.frame(group = "This re-audit",
                                 label = paste0(sp_nice[sp$dataset], " (", sp_method, "), k = ", sp$k),
                                 r = sp$r, lower = sp$lower, upper = sp$upper))
}

all <- rbind(published, ours)
all$out <- all$group == "This re-audit"
write.csv(all[, 1:5], file.path(RES_DIR, "results_summary_all_estimates.csv"), row.names = FALSE)

draw <- function() {
  n <- nrow(all)
  newgrp <- c(FALSE, all$group[-1] != all$group[-n])
  y <- -cumsum(1 + 1.2 * newgrp); y <- y - min(y) + 1           # extra space between groups
  par(mar = c(4, 22, 1, 1))
  plot(NA, xlim = c(-0.7, 0.9), ylim = c(0.5, max(y) + 1), axes = FALSE, ann = FALSE)
  ticks <- round(seq(-0.6, 0.8, 0.2), 1)
  axis(1, at = ticks, labels = format(ticks, nsmall = 1)); title(xlab = "Pooled correlation r (95% interval)")
  abline(v = 0, lty = 2, col = "gray50")
  segments(all$lower, y, all$upper, y, lwd = 1.5)
  points(all$r, y, pch = ifelse(all$out, ifelse(grepl("MCMCglmm", all$label), 17, 18), 15),
         cex = ifelse(grepl("metafor", all$label) & all$out, 1.4, 1.1))
  mtext(all$label, side = 2, at = y, las = 1, line = 0.5, cex = 0.7)
  first <- !duplicated(all$group)
  mtext(all$group[first], side = 2, at = y[first] + 0.6, las = 1, line = 0.5, cex = 0.75, font = 2)
}
height <- 5 + 0.25 * max(0, nrow(all) - 11)   # taller when sparrow rows are added
pdf(file.path(FIG_DIR, "figure_summary_all_estimates.pdf"), width = 9, height = height); draw(); dev.off()
png(file.path(FIG_DIR, "figure_summary_all_estimates.png"), width = 9, height = height, units = "in", res = 300); draw(); dev.off()
tiff(file.path(FIG_DIR, "figure_summary_all_estimates.tif"), width = 9, height = height, units = "in", res = 300, compression = "lzw"); draw(); dev.off()
print(all[, c("group", "label", "r", "lower", "upper")], row.names = FALSE)
