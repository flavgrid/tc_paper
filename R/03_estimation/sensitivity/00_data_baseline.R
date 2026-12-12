# ============================================================================
# 00_data_baseline.R : data and baseline for the sensitivity battery (fixest)
# ----------------------------------------------------------------------------
#   0. options
#   1. data             (all variables, then lags and leads)
#   2. baseline regression
# Saves everything the item scripts need in OUT_DIR/sens_data.RDS.
# Item scripts: 01_leads.R ... 08_radius.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))   # cal_make, packr, ... used by A_setup.R
source(file.path(CODE_DIR, "03_estimation/sensitivity/fn-&-sens.R"))
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")      # list_df.RDS and results go here
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 0. OPTIONS
# ============================================================================
SELECT_DATA <- 1                      # headline + divisions (as in hdl_est.R)
FP <- 1; FY <- 2000; LP <- 12; LY <- 2024
P   <- 12                             # lags 0..P
FL  <- 3                              # leads 1..FL
CUT <- 17                             # last day of PSA's second price collection (15th-17th)
FE  <- "region_id + date_id + region_id^month"

# ============================================================================
# 1. DATA
# ============================================================================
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

# -- day of the storm in the month (item 3) ------------------------------------
# matched on ids, before any re-ordering of the rows
pw  <- read.csv(file.path(EST_IN, "panel_wind.csv"))
pr  <- read.csv(file.path(EST_IN, "panel_rain.csv"))
key <- paste(ids$region, ids$date)

iw <- match(key, key_of(pw))
ir <- match(key, key_of(pr))
stopifnot(!anyNA(iw), !anyNA(ir))

data$day_w  <- pw$peak_day[iw]
data$day_r  <- pr$day24[ir]
data$late_w <- as.integer(!is.na(data$day_w) & data$day_w > CUT)   # 1 = after day CUT
data$late_r <- as.integer(!is.na(data$day_r) & data$day_r > CUT)

# pooled upper categories and their late-month interaction
data$wu      <- data$w3 + data$w4              # TY or STY
data$ru      <- data$r3 + data$r4              # intense or torrential
data$wu_late <- data$wu * data$late_w
data$ru_late <- data$ru * data$late_r

# -- region, island, year, trend (item 4) --------------------------------------
island_of <- c(NCR = "Luzon", CAR = "Luzon", `Ilocos Region` = "Luzon", `Cagayan Valley` = "Luzon",
               `Central Luzon` = "Luzon", Calabarzon = "Luzon", Mimaropa = "Luzon", `Bicol Region` = "Luzon",
               `Western Visayas` = "Visayas", `Central Visayas` = "Visayas", `Eastern Visayas` = "Visayas",
               `Zamboanga Peninsula` = "Mindanao", `Northern Mindanao` = "Mindanao", `Davao Region` = "Mindanao",
               Soccsksargen = "Mindanao", Caraga = "Mindanao", ARMM = "Mindanao")
data$region <- ids$region
data$island <- unname(island_of[data$region])
data$year   <- as.integer(substr(ids$date, 1, 4))
data$trend  <- data$date_id
stopifnot(!anyNA(data$island))

# -- order by region and date, then shifted shocks, lags and leads -------------
setDT(data)
setorder(data, region_id, date_id)

shocks <- c("w1", "w2", "w3", "w4", "r1", "r2", "r3", "r4")

# shift: storms after day CUT are dated to the next month (w1s, ..., r4s)
for (s in shocks) {
  lt <- if (startsWith(s, "w")) "late_w" else "late_r"
  data[, paste0(s, "s") := pmax(get(s) * (1 - get(lt)),
                                data.table::shift(get(s) * get(lt), 1, fill = 0)), by = region_id]
}

lagged <- c(shocks, "c1", "wu", "ru", "wu_late", "ru_late", paste0(shocks, "s"))
for (v in lagged) for (l in 0:P)
  data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]
for (v in shocks) for (l in 1:FL)
  data[, paste0(v, "_f", l) := data.table::shift(get(v), -l), by = region_id]

# -- regressor names -----------------------------------------------------------
X  <- paste0(rep(shocks, each = P + 1), "_l", 0:P)    # shock lags  (w1_l0, ..., r4_l12)
C  <- paste0("c1_l", 0:P)                             # control lags
LD <- paste0(rep(shocks, each = FL), "_f", 1:FL)      # shock leads (w1_f1, ..., r4_f3)

shocks_p <- c("w1", "w2", "wu", "r1", "r2", "ru")
XP  <- paste0(rep(shocks_p, each = P + 1), "_l", 0:P)                          # pooled upper cats
XPL <- paste0(rep(c("wu_late", "ru_late"), each = P + 1), "_l", 0:P)           # late interactions
XS  <- paste0(rep(paste0(shocks, "s"), each = P + 1), "_l", 0:P)               # shifted

lab <- c(w1 = "TS", w2 = "STS", w3 = "TY", w4 = "STY",
         r1 = "Moderate", r2 = "Heavy", r3 = "Intense", r4 = "Torrential")

# -- region-month key in the sorted order (used to match the alt panels) ------
key_d <- paste(data$region, sprintf("%04d-%02d-01", data$year, data$month))   # rows as sorted now

# ============================================================================
# 2. BASELINE REGRESSION (same as hdl_est.R, no leads)
# ----------------------------------------------------------------------------
# y = 12 lags of the 8 shocks + 12 lags of non-TC rain
#     | region + date + region x calendar month FE, Driscoll-Kraay SE
# ============================================================================
fml_base_y1 <- as.formula(paste("y1 ~", paste(c(X, C), collapse = " + "), "|", FE))
fml_base_y2 <- as.formula(paste("y2 ~", paste(c(X, C), collapse = " + "), "|", FE))

est_base_y1 <- feols(fml_base_y1, data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_base_y2 <- feols(fml_base_y2, data = data, panel.id = ~ region_id + date_id, vcov = "DK")

saveRDS(list(y1 = est_base_y1, y2 = est_base_y2), file.path(OUT_DIR, "est_baseline.RDS"))

sapply(c("w3", "w4", "r3", "r4"), function(s)
  100 * c(full = sum(coef(est_base_y1)[paste0(s, "_l", 0:2)])))

# ============================================================================
# SAVE what the item scripts need
# ============================================================================
saveRDS(mget(c("data", "pw", "pr", "key_d",
               "SELECT_DATA", "FP", "FY", "LP", "LY", "P", "FL", "CUT", "FE",
               "shocks", "shocks_p", "X", "C", "LD", "XP", "XPL", "XS", "lab",
               "fml_base_y1", "fml_base_y2", "est_base_y1", "est_base_y2")),
        file.path(OUT_DIR, "sens_data.RDS"))
