rm(list = ls()); gc()

# ============================================================================
# RUN ALL — tropical cyclone wind exposure pipeline
# ----------------------------------------------------------------------------
#   A_best_track_data_creation.R  IBTrACS + Xu -> hourly interpolated track
#   B_wind_estimation.R           track -> per-storm wind field (sparse .RDS)
#   C_measures.R                  wind field + zones + pop -> zone-month panel
# ============================================================================

library(data.table)
library(lubridate)
library(terra)
library(geosphere)
library(sf)
library(dplyr)
library(jsonlite)

# ============================================================================
# PATHS
# ============================================================================
source("config.R")                     # ROOT, DIR_RAW, DIR_GEN, EST_IN
DIR_FILES <- file.path(CODE_DIR, "01_wind")
OUT_DIR   <- file.path(ROOT, "output/wind_field")
EST_DIR   <- EST_IN

for (d in c(DIR_GEN, OUT_DIR, EST_DIR))
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# -- inputs (stage A) --------------------------------------------------------
# IBTRACS_CSV is set in config.R from config_data.R (IBTrACS version)
XU_CSV      <- file.path(DIR_RAW, "best_track/xuetal/Xu et al Western Pacific.csv")
LAND_SHP    <- file.path(DIR_RAW, "shp/shapefile")          # for dist-to-land
POP_TMPL    <- file.path(DIR_RAW, "pop/ghs_pop_%d.tif")

# -- outputs -----------------------------------------------------------------
BT_DATA       <- file.path(DIR_GEN, "bt_data_wind.csv")
INDICES_RDS   <- file.path(OUT_DIR, "windfield_estimation.RDS")
STATUS_RDS    <- file.path(OUT_DIR, "windfield_status.rds")
PANEL_CSV     <- file.path(EST_DIR, "panel_wind.csv")
STORM_CSV     <- file.path(OUT_DIR, "storm_dt.csv")
CATALOG_CSV   <- file.path(EST_DIR, "wind_catalog.csv")

# ============================================================================
# PARAMETERS — stage A (track construction)
# ============================================================================
passr34 <- 5        # 1-2-1 smoothing passes, R34
passrm  <- 5        # 1-2-1 smoothing passes, Rmax

# ============================================================================
# PARAMETERS — stage B (wind field)
# ============================================================================
GRID_SPEC <- list(lon_min = 115, lon_max = 130,
                  lat_min =   4, lat_max =  22,
                  res     = 0.1)

TAU               <- 0.5
RMAX_TAU          <- 0.7
PREFER_CK22       <- FALSE   # TRUE = always derive Rmax from R34
BIAS_ADJUST       <- FALSE   # TRUE = apply CK22 Eq.8 for Rmax > 60 km
REGION_DIST_KM    <- 350     # keep obs within this hull distance of land
LAND_FRICTION     <- 0.8     # surface wind reduction over land
DT_HOURS          <- 0.25      # track is interpolated quarter hourly

# Thresholds B pre-computes the duration-integrated exposure for. C picks one
# of these as THR.
THR_GRID <- c(17.5, 25.7, 33)

WIND_10MIN  <- TRUE    # TRUE = convert 1-min model winds to 10-min (PAGASA basis)
GUST_FACTOR <- 0.88    # 1-min -> 10-min factor (WMO / Harper et al. 2010)
WIND_FACTOR <- if (WIND_10MIN) GUST_FACTOR else 1

# ============================================================================
# PARAMETERS — stage C (wind_measures)
# ============================================================================
# THE threshold, m/s. Must be in THR_GRID.
THR <- 17.5
stopifnot(THR %in% THR_GRID)

# Thinking of implementing the sigmoid function
# SIG_Vh <- 84.7

# -- weights labels vector ---------------------------------------------------
WEIGHT_LABELS <- c("AREA", "POP", "HUB")

FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R

POP_EPOCHS <-  seq(2000,2020, by = 5)
TIME_VAR   <- list("POP"    = POP_EPOCHS)

CAT_SCALE <- "PAGASA"

REGION  <- list(path = file.path(DIR_RAW, "shp/shp cut"),
                field = "shape1")

# Three economic hubs (Manila, Cebu, Davao) . Each hub's influence spreads over
# nearby cells via exponential distance decay
HUBS <- data.table(
  name = c("manila", "cebu", "davao"),
  lat  = c(14.5995,  10.3157, 7.1907),
  lon  = c(120.9842, 123.8854, 125.4553)
)
HUB_DECAY_KM <- 100
MULTI_UNION <- FALSE

# ============================================================================
# STAGE CACHING
# ============================================================================
# TRUE forces a re-run even if the output is present and parameters match.
OVERWRITE <- c(A = FALSE, B = FALSE, C = TRUE)

.params_file <- function(stage) file.path(OUT_DIR, sprintf("_params_%s.json", stage))

.params_string <- function(p) as.character(jsonlite::toJSON(p, auto_unbox = TRUE, digits = 12))

#' Run a stage if it is missing, stale, or forced.
run_stage <- function(stage, script, outputs, params) {
  pf      <- .params_file(stage)
  now     <- .params_string(params)
  before  <- if (file.exists(pf)) paste(readLines(pf, warn = FALSE), collapse = "") else NA_character_
  present <- all(file.exists(outputs))
  stale   <- is.na(before) || !identical(before, now)
  
  if (!OVERWRITE[[stage]] && present && !stale) {
    cat(sprintf("[%s] up to date, skipping\n", stage))
    return(invisible(FALSE))
  }
  why <- if (OVERWRITE[[stage]]) "forced" else if (!present) "output missing" else "parameters changed"
  cat(sprintf("\n[%s] running (%s)\n", stage, why))
  
  source(file.path(DIR_FILES, script))
  writeLines(now, pf)
  invisible(TRUE)
}


# ============================================================================
# SOURCE FUNCTIONS
# ============================================================================
source(file.path(DIR_FILES, "fn-&-wind_model.R"))
source(file.path(DIR_FILES, "fn-&-grid_projection.R"))
source(file.path(DIR_FILES, "fn-&-input_selection.R"))
source(file.path(DIR_FILES, "fn-&-measures.R"))
source(file.path(DIR_FILES, "fn-&-weights.R"))

# ============================================================================
# RUN
# ============================================================================
run_stage(
  "A", "A_best_track_wind.R",
  outputs = BT_DATA,
  params  = list(ibtracs = IBTRACS_CSV, ibtracs_md5 = unname(tools::md5sum(IBTRACS_CSV)),
                 xu = XU_CSV, land = LAND_SHP,
                 passr34 = passr34, passrm = passrm, dt_h = DT_HOURS)
)

run_stage(
  "B", "B_wind_estimation.R",
  outputs = c(INDICES_RDS, STATUS_RDS),
  params  = list(grid = GRID_SPEC, thr_grid = THR_GRID, dt_hours = DT_HOURS,
                 prefer_ck22 = PREFER_CK22, bias_adjust = BIAS_ADJUST,
                 region_dist_km = REGION_DIST_KM, land_friction = LAND_FRICTION,
                 tau = TAU, rmax_tau = RMAX_TAU,
                 wind_10min = WIND_10MIN, gust_factor = GUST_FACTOR,
                 tracks = unname(tools::md5sum(BT_DATA)))   # new IBTrACS -> rerun
)

run_stage(
  "C", "C_wind_measures.R",
  outputs = c(PANEL_CSV, STORM_CSV, CATALOG_CSV),
  params  = list(thr = THR, years = c(FY,LY), cat_scale = CAT_SCALE,
                 weight_labels = WEIGHT_LABELS, time_var = TIME_VAR,
                 hubs = HUBS, hub_decay_km = HUB_DECAY_KM, multi_union = MULTI_UNION,
                 region = REGION, pop = POP_TMPL)
)



