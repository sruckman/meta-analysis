# =============================================================================
# 01_effect_sizes.R
# Re-audit of Ruckman et al. (2024): convert the corrected data to signed r and
# Fisher's Z, and build the four datasets used in the reply.
#
# Fixes relative to the original "Effect Size Calculations.R":
#   - t:    sign is kept (the original squared t, so every t became positive)
#   - F:    converted to r = sqrt(F*df1 / (F*df1 + df2)), not to R-squared
#   - X2:   signed using the `direction` column; df = 1 uses phi = sqrt(X2/N);
#           df > 1 uses the reported p-value, z = qnorm(1 - p/2), r = z/sqrt(N)
#   - mean: biserial r from metafor::escalc(measure = "RBIS") (fixes the
#           parenthesis bug); positive when the darker / more colorful group
#           (mean2, Color3) has the higher mean
#   - Wilcoxon / Mann-Whitney: entered as X2 = z^2 (df = 1), signed the same way
# These conversions follow Sanchez-Tojar & D'Amelio (2026), with the sign
# taken from the paper (our `direction` column), not from the test statistic.
#
# Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/01_effect_sizes.R").
# =============================================================================

library(metafor)

REAUDIT <- "reaudit-analysis/data"                  # corrected data
OUT     <- "reaudit-analysis/results/effect_sizes"  # effect-size files

main_raw  <- read.csv(file.path(REAUDIT, "corrected_dataset.csv"), check.names = FALSE,
                      stringsAsFactors = FALSE, encoding = "UTF-8")
added_raw <- read.csv(file.path(REAUDIT, "corrected_dataset_sensitivity_additions.csv"),
                      check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")

# Species dropped in Sensitivity 2
DOMESTIC_OR_NONVISUAL <- c("Canis lupus familiaris",   # dog (Kim 2010)
                           "Gallus gallus domesticus", # chicken (Karlsson, Nie, O'Connor 2011)
                           "Mus musculus",             # lab mouse (Carola 2014)
                           "Phymactis clematis")       # sea anemone (Brace 1981)

num <- function(x) suppressWarnings(as.numeric(x))

to_r <- function(d) {
  d <- d[d$decision == "include", ]
  for (cc in c("Sample.Size","Test.Statistic","df1","df2","r","n1","mean1","sd1","se1",
               "n2","mean2","sd2","se2")) d[[cc]] <- num(d[[cc]])
  d$p.num <- num(gsub("[<>= ]", "", d$p.value))

  # SD from SE where only SE was entered
  d$sd1 <- ifelse(is.na(d$sd1) & !is.na(d$se1), d$se1 * sqrt(d$n1), d$sd1)
  d$sd2 <- ifelse(is.na(d$sd2) & !is.na(d$se2), d$se2 * sqrt(d$n2), d$sd2)

  dir <- trimws(as.character(d$direction)); dir[is.na(dir)] <- ""
  # sign for unsigned statistics: "-" from the paper, otherwise positive
  # ("?" = paper gives no direction; "0" = no difference; both kept positive,
  #  as in the original analysis, and counted below)
  sgn <- ifelse(dir == "-", -1, 1)

  d$rho <- NA_real_; d$rho_method <- NA_character_
  N <- d$Sample.Size

  # means: biserial r (escalc); mean2/sd2/n2 = darker or more colorful group
  i <- d$Stat.Test == "mean"
  es <- escalc(measure = "RBIS", m1i = d$mean2[i], sd1i = d$sd2[i], n1i = d$n2[i],
               m2i = d$mean1[i], sd2i = d$sd1[i], n2i = d$n1[i])
  d$rho[i] <- as.numeric(es$yi); d$rho_method[i] <- "RBIS (escalc)"

  # t: r = t / sqrt(t^2 + df); df1 if reported, otherwise N - 2. Sign kept,
  # and a paper-based "-" overrides an unsigned positive t.
  i <- d$Stat.Test == "t"
  df_t <- ifelse(is.na(d$df1[i]), N[i] - 2, d$df1[i])
  rt <- d$Test.Statistic[i] / sqrt(d$Test.Statistic[i]^2 + df_t)
  rt <- ifelse(sgn[i] < 0, -abs(rt), rt)
  d$rho[i] <- rt; d$rho_method[i] <- "t to r"

  # F (df1 = 1): r = sqrt(F*df1/(F*df1 + df2)); sign from a negative F or direction
  i <- d$Stat.Test == "F"
  f <- abs(d$Test.Statistic[i])
  rf <- sqrt(f * d$df1[i] / (f * d$df1[i] + d$df2[i]))
  s_f <- ifelse(d$Test.Statistic[i] < 0 | sgn[i] < 0, -1, 1)
  d$rho[i] <- rf * s_f; d$rho_method[i] <- "F to r"

  # X2: df = 1 -> phi; df > 1 -> p to z
  i <- d$Stat.Test == "X2"
  df_x <- ifelse(is.na(d$df1), 1, d$df1)
  i1 <- i & df_x <= 1
  d$rho[i1] <- sqrt(abs(d$Test.Statistic[i1]) / N[i1]) * sgn[i1]; d$rho_method[i1] <- "X2 df1 to phi"
  i2 <- i & df_x > 1
  z <- qnorm(1 - d$p.num[i2] / 2)
  d$rho[i2] <- (z / sqrt(N[i2])) * sgn[i2]; d$rho_method[i2] <- "X2 df>1: p to z"

  # r: as entered (already signed)
  i <- d$Stat.Test == "r"
  d$rho[i] <- d$r[i]; d$rho_method[i] <- "r"

  # bound, Fisher's Z, sampling variances
  d$rho_b    <- pmin(pmax(d$rho, -0.99), 0.99)
  d$vi_r     <- (1 - d$rho_b^2)^2 / (N - 1)
  d$Fisher_Z <- atanh(d$rho_b)
  d$SE_Z     <- 1 / sqrt(N - 3)
  # RBIS rows: use escalc's own variance for r
  i <- d$Stat.Test == "mean"
  d$vi_r[i] <- as.numeric(es$vi)

  d$animal   <- d$Species
  d$domestic_or_nonvisual <- d$Species %in% DOMESTIC_OR_NONVISUAL
  d
}

main  <- to_r(main_raw)
added <- to_r(added_raw)
main$set <- "main"; added$set <- "added"

keep <- c("Study","Authors","Publication.Year","Species","animal","Classification","Stat.Test",
          "Sample.Size","direction","rho","rho_b","vi_r","Fisher_Z","SE_Z","rho_method",
          "domestic_or_nonvisual","set","status","effect_id")
both <- rbind(main[, keep], added[, keep])

datasets <- list(
  main                     = main[, keep],
  main_plus_added          = both,
  main_no_domestic         = main[!main$domestic_or_nonvisual, keep],
  main_plus_added_no_domestic = both[!both$domestic_or_nonvisual, keep]
)

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (nm in names(datasets)) write.csv(datasets[[nm]], file.path(OUT, paste0("es_", nm, ".csv")), row.names = FALSE)

# --- checks -------------------------------------------------------------------
cat("Rows per dataset:\n"); print(sapply(datasets, nrow))
cat("\nStudies per dataset:\n"); print(sapply(datasets, function(x) length(unique(sub(" - .*$", "", x$Study)))))
cat("\nMissing effect sizes (should be 0):", sum(is.na(both$rho)), "\n")
if (any(is.na(both$rho))) print(both[is.na(both$rho), c("Study","Stat.Test")])
cat("\nRows with no direction in the paper ('?' or '0'), kept positive:",
    sum(trimws(both$direction) %in% c("?","0")), "\n")
cat("\nMean r by statistic type (main):\n"); print(round(tapply(main$rho, main$Stat.Test, mean), 3))
cat("\nShare negative (main):", round(mean(main$rho < 0), 3), "\n")
