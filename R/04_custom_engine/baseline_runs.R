# ============================================================================
# baseline_runs.R : custom engine, baseline DL for every CPI division
# ----------------------------------------------------------------------------
# Estimates the baseline (wind and rain categories, lags 0-12, lags of non-TC
# rain, region + time + region x month FE, Driscoll-Kraay SEs) for headline,
# the 12 divisions and food (cat_1_1). Results: output/estimation/
# results_baseline_<cat>_12_seas.rds, read by C_paper_outputs.R.
#
# Previously temp_runner.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
R_DIR   <- file.path(CODE_DIR, "04_custom_engine")
OUT_DIR <- OUT_EST

source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))
source(file.path(R_DIR, "fn-&-build_estim_data.R"))
source(file.path(R_DIR, "fn-&-build_design.R"))
source(file.path(R_DIR, "fn-&-run_spec.R"))

SELECT_DATA <- 1                       # headline + divisions (+ cat_1_1)
FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R

source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
catalog   <- readRDS(file.path(OUT_DIR, "catalog.RDS"))
prep_data <- readRDS(file.path(OUT_DIR, "list_df.RDS"))
prep_data$depvar <- prep_data$depvar_all          # keep cat_1_1 as a dependent variable

# -- baseline specification ---------------------------------------------------
N_LAGS       <- 12
DEPVAR_list  <- catalog$cpi_catalog$name
WIND_MEASURE <- resolve_measure("cat", catalog$wind_catalog)
RAIN_MEASURE <- resolve_measure("cat", catalog$rain_catalog)
CTRL_MEASURE <- "accum_ntc_AREA"                   # non-TC rainfall
LAG_CTRL     <- c("accum_ntc_AREA" = TRUE)
TIME_FE <- TRUE; REGION_FE <- TRUE; REGION_MONTH <- TRUE
SEs   <- "dk"
ALPHA <- 0.05

for (DEPVAR in DEPVAR_list) {
  label <- paste0("baseline_", DEPVAR, "_", N_LAGS)
  ed  <- build_estim_data(prep_data, pl = N_LAGS, dep_v = DEPVAR,
                          windm = WIND_MEASURE, rainm = RAIN_MEASURE,
                          ctrlm = CTRL_MEASURE, lag_ctrl = LAG_CTRL, lags = NULL,
                          omit_region = NULL, ctrl_catalog = catalog$ctrl_catalog,
                          int_list = NULL, int_term = NULL, time_fe = TIME_FE,
                          std_int = NULL)
  dz  <- build_design(ed, time_fe = TIME_FE, region_fe = REGION_FE,
                      substr_fe = "time", region_month = REGION_MONTH)
  run_spec(dz, SAVE_DIR = OUT_DIR, label = label,
           select_SEs = SEs, alpha = ALPHA, overwrite = TRUE)
}
cat("baseline_runs.R done.\n")
