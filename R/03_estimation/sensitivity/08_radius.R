# ============================================================================
# 08_radius.R : item 5, rain radius (food)
# ----------------------------------------------------------------------------
#   300 / 700 km panels from alt_measures/alt_rain_radius.R
# Needs sens_data.RDS from 00_data_baseline.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/sensitivity/fn-&-sens.R"))
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")
list2env(readRDS(file.path(OUT_DIR, "sens_data.RDS")), envir = globalenv())

H_ALT <- c(1, 3, 6)                    # horizons shown in the table

# ============================================================================
# 12. ITEM 5: RAIN RADIUS (food)
# ----------------------------------------------------------------------------
# TC rain attributed within RADII km instead of 500 km. Both the rain dummies
# AND the non-TC rain control change with the radius (non-TC = total - TC rain).
# Panels from alt_measures/alt_rain_radius.R: est_inputs/alt/rain_r<R>/.
# Wind is unchanged. Columns: r1_<R>..r4_<R>, c1_<R>.
# ============================================================================
RADII <- c(300, 700)

for (R in RADII) {
  f_r <- file.path(EST_IN, "alt", paste0("rain_r", R))
  prr <- read.csv(file.path(f_r, "panel_rain.csv"))
  ctr <- readRDS(file.path(f_r, "panel_control.RDS"))$total_rain
  i_r <- match(key_d, key_of(prr)); i_c <- match(key_d, key_of(ctr))
  stopifnot(!anyNA(i_r), !anyNA(i_c))
  data[[paste0("r1_", R)]] <- prr$cat_moderate[i_r]
  data[[paste0("r2_", R)]] <- prr$cat_heavy[i_r]
  data[[paste0("r3_", R)]] <- prr$cat_intense[i_r]
  data[[paste0("r4_", R)]] <- prr$cat_torrential[i_r]
  data[[paste0("c1_", R)]] <- ctr$accum_ntc_AREA[i_c]
  for (v in paste0(c("r1_", "r2_", "r3_", "r4_", "c1_"), R)) for (l in 0:P)
    data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]
}

# how many region-months per rain class, by radius (baseline = 500 km)
sapply(c(`500` = "", setNames(paste0("_", RADII), RADII)), function(sfx)
  sapply(c("r1", "r2", "r3", "r4"), function(r) sum(data[[paste0(r, sfx)]], na.rm = TRUE)))

# -- models: baseline (500 km) and each radius -----------------------------------
est_rad <- c(list(`500 km (baseline)` = est_base_y2),
             setNames(lapply(RADII, function(R) {
               xr <- c(lagn(c("w1", "w2", "w3", "w4")),
                       lagn(paste0(c("r1_", "r2_", "r3_", "r4_"), R)))
               cr <- paste0("c1_", R, "_l", 0:P)
               feols(as.formula(paste("y2 ~", paste(c(xr, cr), collapse = " + "), "|", FE)),
                     data = data, panel.id = ~ region_id + date_id, vcov = "DK")
             }), paste(RADII, "km")))

# -- table: upper categories at h = 1, 3, 6 ---------------------------------------
sfx_of <- c("", paste0("_", RADII))                       # regressor suffix per model
tab_rad <- do.call(rbind, lapply(c(TY = "w3", STY = "w4", Intense = "r3", Torrential = "r4"), function(s)
  t(sapply(seq_along(est_rad), function(j) {
    v <- if (startsWith(s, "r")) paste0(s, sfx_of[j]) else s
    sapply(H_ALT, function(h) cell_s(est_rad[[j]], v, h))
  }))))
rownames(tab_rad) <- paste(rep(c("TY", "STY", "Intense", "Torrential"), each = length(est_rad)),
                           names(est_rad), sep = ", ")
colnames(tab_rad) <- paste0("h=", H_ALT)
print(noquote(tab_rad))

L_SHOW <- 0:4
rn <- c("r1", "r2", "r3", "r4"); wn <- c("w3", "w4")
dict_rad <- c(
  setNames(rep(paste0(rep(rn, each = length(L_SHOW)), " L", L_SHOW), 3),
           c(outer(paste0(rep(rn, each = length(L_SHOW)), "_l", L_SHOW), "", paste0),
             paste0(rep(rn, each = length(L_SHOW)), "_300_l", L_SHOW),
             paste0(rep(rn, each = length(L_SHOW)), "_700_l", L_SHOW))),
  setNames(paste0(rep(wn, each = length(L_SHOW)), " L", L_SHOW),
           paste0(rep(wn, each = length(L_SHOW)), "_l", L_SHOW)))

etable(est_rad, dict = dict_rad,
       keep = "%^(r[1-4]|w[34])(_300|_700)?_l[0-4]$",
       digits = 3, signif.code = c("***" = 0.01, "**" = 0.05, "*" = 0.10))
