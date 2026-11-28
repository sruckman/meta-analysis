# =============================================================================
# run_overnight.R
# Runs everything that is left in one go:
#   - 08_heterogeneity.R here, right away (seconds)
#   - 06_pubbias_year.R and 07_moderators_subsets.R as two background R
#     processes in parallel (full chains, roughly 8 to 10 hours)
#
# Set the R working directory to the root of the repository, then
# source("reaudit-analysis/scripts/run_overnight.R").
# You can close RStudio after it starts: the background runs keep going.
# Progress goes to reaudit-analysis/results/logs/<script>.log and errors or
# warnings to <script>_errors.log.
# Each script runs its quick metafor part first, so an error shows up in the
# log within minutes.
# =============================================================================

LOG_DIR <- "reaudit-analysis/results/logs"
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") rscript <- paste0(rscript, ".exe")   # system2 quotes it itself

launch <- function(script) {
  base <- file.path(LOG_DIR, sub("\\.R$", "", script))
  system2(rscript, file.path("reaudit-analysis", "scripts", script),
          stdout = paste0(base, ".log"), stderr = paste0(base, "_errors.log"), wait = FALSE)
  cat("Started", script, "-> logs:", paste0(base, ".log"), "and", paste0(base, "_errors.log"), "\n")
}

source("reaudit-analysis/scripts/08_heterogeneity.R")
launch("06_pubbias_year.R")
launch("07_moderators_subsets.R")
cat("\nBoth runs started at", format(Sys.time(), "%H:%M"),
    ". Check the logs in", LOG_DIR, "\n")
