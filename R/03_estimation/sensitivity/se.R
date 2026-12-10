# ============================================================================
# se.R : sensitivity, alternative standard errors
# ----------------------------------------------------------------------------
# Same coefficients as hdl_est.R; only the variance estimator changes.
#   1. data
#   2. baseline regression (saved)
#   3. residual diagnostics (CD, Wooldridge)
#   4. alternative standard errors   (next step)
# Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))   # cal_make, packr, ... used by A_setup.R

OUT_DIR <- file.path(OUT_EST, "sensitivity", "se")      # list_df.RDS and results go here
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 1. DATA
# ============================================================================
SELECT_DATA <- 1                      # headline + divisions (as in hdl_est.R)
FP <- 1; FY <- 2000; LP <- 12; LY <- 2024
P  <- 12                              # lags 0..P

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

# -- lags 0..P, within each region -----------------------------
setDT(data)
setorder(data, region_id, date_id)

shocks <- c("w1", "w2", "w3", "w4", "r1", "r2", "r3", "r4")
for (v in c(shocks, "c1")) for (l in 0:P)
  data[, paste0(v, "_l", l) := shift(get(v), l), by = region_id]

# -- regressor names -----------------------------------------------------------
X <- paste0(rep(shocks, each = P + 1), "_l", 0:P)    # shock lags  (w1_l0, ..., r4_l12)
C <- paste0("c1_l", 0:P)                             # control lags

# ============================================================================
# 2. BASELINE REGRESSION (same as hdl_est.R)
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

# ============================================================================
# 3. RESIDUAL DIAGNOSTICS (optional, for a referee)
# ----------------------------------------------------------------------------
# Pesaran CD : cross-regional correlation of the residuals (H0: none).
#              Caveat: with date FE the residuals sum to zero across regions
#              each month, so the mean correlation is pushed to -1/(N-1) and
#              CD is mechanically negative (Juodis and Reese 2022). Compare
#              mean_rho with rho_fe = -1/(N-1), and mean_abs_rho with
#              abs_rho_iid = sqrt(2/(pi T)), its value under independence.
# Wooldridge : serial correlation in FE residuals. Regress e_it on e_i,t-1;
#              under H0 the coefficient is -1/(T-1) (Wooldridge 2010, 10.5.4).
#              SE clustered by region.
# ============================================================================
diag_resid <- NULL
for (o in c("y1", "y2")) {
  est <- if (o == "y1") est_base_y1 else est_base_y2
  res <- data.table(region_id = data$region_id[obs(est)],
                    date_id   = data$date_id[obs(est)],
                    e         = resid(est))

  # -- Pesaran CD: T x N matrix of residuals, pairwise correlations
  E   <- as.matrix(dcast(res, date_id ~ region_id, value.var = "e")[, -1])
  nT  <- nrow(E); nN <- ncol(E)
  rho <- cor(E)[upper.tri(diag(nN))]
  CD  <- sqrt(2 * nT / (nN * (nN - 1))) * sum(rho)

  # -- Wooldridge: e_it on e_i,t-1, H0 coefficient = -1/(T-1)
  setorder(res, region_id, date_id)
  res[, e_lag := shift(e, 1), by = region_id]
  ar  <- feols(e ~ e_lag, data = res, vcov = ~ region_id)
  b0  <- -1 / (nT - 1)
  t_w <- (coef(ar)[["e_lag"]] - b0) / se(ar)[["e_lag"]]

  diag_resid <- rbind(diag_resid, data.frame(
    outcome      = o,
    cd_stat      = CD,
    cd_p         = 2 * pnorm(-abs(CD)),
    mean_rho     = mean(rho),
    rho_fe       = -1 / (nN - 1),
    mean_abs_rho = mean(abs(rho)),
    abs_rho_iid  = sqrt(2 / (pi * nT)),
    ar1_coef     = coef(ar)[["e_lag"]],
    ar1_p        = 2 * pt(-abs(t_w), df = nN - 1)))
}
print(diag_resid)
write.csv(diag_resid, file.path(OUT_DIR, "diag_residuals.csv"), row.names = FALSE)
