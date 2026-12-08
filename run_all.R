# ============================================================================
# run_all.R : rebuild everything, in order
# ----------------------------------------------------------------------------
# Each script runs in a fresh R session (they start with rm(list = ls())).
# Run from the repository root, e.g. open tc_paper.Rproj and source this file.
#
# Stages 1-2 rebuild est_inputs/ from the raw data (hours; needs data/raw, see
# README). est_inputs/ is in the repository, so stages 3-5 run without them.
# ============================================================================

RUN <- c(
  wind          = FALSE,   # 1. wind shocks          -> est_inputs/panel_wind.csv
  rain          = FALSE,   # 2. rain shocks + non-TC rain control
                           #    -> est_inputs/panel_rain.csv, panel_control.RDS
  fixest        = TRUE,    # 3. headline and food, fixest engine (main figure)
  event_checks  = TRUE,    #    follow-up checks on the food event decomposition
  sensitivity   = FALSE,   #    sensitivity battery -> output/estimation/sensitivity/
  custom        = TRUE,    # 4. custom engine: appendix tables (slow)
  descriptives  = FALSE    # 5. descriptive maps and tables (needs stages 1-2 outputs)
)

steps <- list(
  wind         = "R/01_wind/run_wind.R",
  rain         = c("R/02_rain/run_rain.R"),   # see README for the flood filter step
  fixest       = c("R/03_estimation/hdl_est.R", "R/03_estimation/fd_est.R"),
  event_checks = "R/03_estimation/event_checks.R",
  sensitivity  = "R/03_estimation/sens_battery.R",
  custom       = c("R/04_custom_engine/baseline_runs.R", "R/04_custom_engine/C_paper_outputs.R"),
  descriptives = "R/05_descriptives/run_descriptives.R"
)

rscript <- file.path(R.home("bin"), "Rscript")
for (st in names(RUN)[RUN]) for (f in steps[[st]]) {
  cat(sprintf("\n===== %s =====\n", f))
  status <- system2(rscript, shQuote(f))
  if (status != 0) stop("Failed: ", f)
}
cat("\nAll done. Paper figures and tables: output/paper/\n")
