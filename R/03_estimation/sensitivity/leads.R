# ============================================================================
# leads.R : sensitivity, leads of the shocks (pre-shock coefficients)
# ----------------------------------------------------------------------------
# Baseline regression of hdl_est.R plus leads 1..3 of the 8 shocks.
#   1. data
#   2. baseline regression (saved)
#   3. regression with leads   (next step)
# Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))   # cal_make, packr, ... used by A_setup.R

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")      # list_df.RDS and results go here
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 1. DATA
# ============================================================================
SELECT_DATA <- 1                      # headline + divisions (as in hdl_est.R)
FP <- 1; FY <- 2000; LP <- 12; LY <- 2024
P  <- 12                              # lags 0..P
FL <- 3                               # leads 1..FL

source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
prep_data <- readRDS(file.path(OUT_DIR, "list_df.RDS"))

# -- identifiers ---------------------------------------------------------------
ids <- prep_data$ids_df
data <- data.frame(region_id = ids$region_id,
                   date_id   = ids$date_id,
                   month     = as.integer(format(as.Date(ids$date), "%m")))

# -- dependent variables: monthly log changes ----------------------------------
data$y1 <- prep_data$depvar[, "cat_0"]          # headline
data$y2 <- prep_data$depvar_all[, "cat_1_1"]    # food (01.1)

# -- shocks: worst category of the region-month (dummies) ----------------------
data$w1 <- prep_data$wshock$cat_TS              # max wind > 17.5 m/s
data$w2 <- prep_data$wshock$cat_STS             # > 24.2 m/s
data$w3 <- prep_data$wshock$cat_TY              # > 32.5 m/s
data$w4 <- prep_data$wshock$cat_STY             # > 51 m/s
data$r1 <- prep_data$rshock$cat_moderate        # max 24h TC rain > 50 mm
data$r2 <- prep_data$rshock$cat_heavy           # > 100 mm
data$r3 <- prep_data$rshock$cat_intense         # > 200 mm
data$r4 <- prep_data$rshock$cat_torrential      # > 300 mm

# -- control: non-TC rainfall --------------------------------------------------
data$c1 <- prep_data$cshock$accum_ntc_AREA

# -- lags 0..P and leads 1..FL, within each region -----------------------------
setDT(data)
setorder(data, region_id, date_id)

shocks <- c("w1", "w2", "w3", "w4", "r1", "r2", "r3", "r4")
for (v in c(shocks, "c1")) for (l in 0:P)
  data[, paste0(v, "_l", l) := shift(get(v), l), by = region_id]
for (v in shocks) for (l in 1:FL)
  data[, paste0(v, "_f", l) := shift(get(v), -l), by = region_id]

# -- regressor names -----------------------------------------------------------
X <- paste0(rep(shocks, each = P + 1), "_l", 0:P)    # shock lags  (w1_l0, ..., r4_l12)
C <- paste0("c1_l", 0:P)                             # control lags
LD <- paste0(rep(shocks, each = FL), "_f", 1:FL)     # shock leads (w1_f1, ..., r4_f3)

# ============================================================================
# 2. BASELINE REGRESSION (same as hdl_est.R, no leads)
# ----------------------------------------------------------------------------
# y = 12 lags of the 8 shocks + 12 lags of non-TC rain
#     | region + date + region x calendar month FE, Driscoll-Kraay SE
# ============================================================================
FE <- "region_id + date_id + region_id^month"

fml_base_y1 <- as.formula(paste("y1 ~", paste(c(X, C), collapse = " + "), "|", FE))
fml_base_y2 <- as.formula(paste("y2 ~", paste(c(X, C), collapse = " + "), "|", FE))

est_base_y1 <- feols(fml_base_y1, data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_base_y2 <- feols(fml_base_y2, data = data, panel.id = ~ region_id + date_id, vcov = "DK")

saveRDS(list(y1 = est_base_y1, y2 = est_base_y2), file.path(OUT_DIR, "est_baseline.RDS"))
