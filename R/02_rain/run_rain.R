rm(list = ls()); gc()

# ============================================================================
# RUN ALL — TC precipitation exposure pipeline
# ----------------------------------------------------------------------------
#   00_download_imerg.R           IMERG half-hourly files      (run separately)
#   A_best_track_data_creation.R  IBTrACS -> 30-min track matched to IMERG files
#   B_month_grids.R               track + IMERG -> monthly sparse rain grids
#   C_measures.R                  rain grids + zones + weight -> zone-month panel
#
# THIS FILE IS THE ONLY PLACE PARAMETERS ARE SET. Mirrors run_all_wind.R.
# ============================================================================

library(data.table)
library(lubridate)
library(dplyr)
library(terra)
library(geosphere)
library(sf)
library(ncdf4)
library(jsonlite)

# ============================================================================
# PATHS
# ============================================================================
source("config.R")                     # ROOT, DIR_RAW, DIR_GEN, EST_IN
DIR_FILES <- file.path(CODE_DIR, "02_rain")
OUT_DIR   <- file.path(ROOT, "output/rain_field")
EST_DIR   <- EST_IN
OUT_MGRID <- file.path(OUT_DIR, "monthly_grids")
ALL_GRID    <-  file.path(OUT_DIR, "total_accum")

for (d in c(DIR_GEN, OUT_DIR, OUT_MGRID, EST_DIR, ALL_GRID))
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# -- inputs ------------------------------------------------------------------
# IBTRACS_CSV is set in config.R from config_data.R (IBTrACS version)
LAND_SHP    <- file.path(DIR_RAW, "shp/shapefile")
# IMERG_DIR and IMERG_MANIFEST are set in config.R
POP_TMPL    <- file.path(DIR_RAW, "pop/ghs_pop_%d.tif")
FLOOD_DIR   <- file.path(DIR_RAW, "flood")   # where 002_prepare_flood_raster.R writes its output


# -- outputs -----------------------------------------------------------------
BT_DATA             <- file.path(DIR_GEN, "bt_data_rain.csv")
BT_DATA_PREV        <- file.path(DIR_GEN, "bt_data_rain_prev.csv")   # A's previous output, until B has used it
GRID_RDS            <- file.path(OUT_DIR, "imerg_grid.RDS")   # written by B, read by C
PANEL_CSV           <- file.path(EST_DIR, "panel_rain.csv")
CATALOG_CSV         <- file.path(EST_DIR, "rain_catalog.csv")
PANEL_CONTROL_RDS   <- file.path(EST_DIR, "panel_control.RDS")
CATALOG_CONTROL_CSV <- file.path(EST_DIR, "catalog_control.csv")

source(file.path(DIR_FILES, "fn-&-rain.R"))

# ============================================================================
# PARAMETERS — stage A (track selection and IMERG matching)
# ============================================================================
BASIN_BOX    <- list(lat_min = 3, lat_max = 28, lon_min = 110, lon_max = 135)
KEEP_NEAR_KM <- 1000     # keep a storm if it ever comes this close to land


# ============================================================================
# PARAMETERS — stage B (monthly rain grids)
# ============================================================================
RADIUS_KM     <- 500     # rain within this distance of a centre is attributed to the TC

RAIN_WINDOWS  <- c(6, 12, 24, 72)    # rolling-maximum windows, hours

# Frames read before each month begins so a rolling window straddling the month
# boundary is complete. Set to 0 to reproduce the old truncating behaviour.
WARMUP_H <- max(RAIN_WINDOWS)

# FALSE = keep monthly grids already on disk and only build the missing ones,
#         plus the months whose tracks or IMERG files changed (B and D keep a
#         fingerprint of each month's inputs in _month_inputs.csv).
# TRUE  = rebuild every month. Set TRUE after changing RADIUS_KM, RAIN_WINDOWS,
#         or WARMUP_H, since those change the grids themselves.
REBUILD_ALL_MONTHS <- FALSE
# ============================================================================
# PARAMETERS — stage C (measures)
# ============================================================================
RETURN_PERIOD <- "100yr"

THR_MM       <- 200      # THE threshold, mm, applied to the THR_WINDOW_H maximum
THR_WINDOW_H <- 24
stopifnot(THR_WINDOW_H %in% RAIN_WINDOWS)

# -- weights labels vector ---------------------------------------------------
WEIGHT_LABELS <- c("AREA", "POP", "HUB")
FLOOD_IN <- TRUE

FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R

POP_EPOCHS <-  seq(2000,2020, by = 5)
TIME_VAR   <- list("POP"    = POP_EPOCHS,
                   "POP_fl" = POP_EPOCHS)

CAT_SCALE <- "cat4"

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

PANEL_WINDOWS <- c(6,24,72)          # or c(24), or c(24, 72)
PANEL_DAYS    <- TRUE                  # carry day_peak for each

# ============================================================================
# STAGE CACHING
# ============================================================================
OVERWRITE <- c(A = FALSE, B = FALSE, C = TRUE, D = TRUE)

.params_file   <- function(stage) file.path(OUT_DIR, sprintf("_params_%s.json", stage))
.params_string <- function(p) as.character(jsonlite::toJSON(p, auto_unbox = TRUE, digits = 12))

#' Run a stage if its output is missing, its parameters changed, or it is forced.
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
# RUN
# ============================================================================
run_stage(
  "A", "A_best_track_rain.R",
  outputs = BT_DATA,
  params  = list(ibtracs = IBTRACS_CSV, ibtracs_md5 = unname(tools::md5sum(IBTRACS_CSV)),
                 land = LAND_SHP, imerg = IMERG_DIR, imerg_files = file_md5(IMERG_MANIFEST),
                 box = BASIN_BOX, keep_near_km = KEEP_NEAR_KM,
                 years = c(FY,LY))
)

run_stage(
  "B", "B_month_grids.R",
  outputs = GRID_RDS,
  params  = list(radius_km = RADIUS_KM,
                 windows = RAIN_WINDOWS, warmup_h = WARMUP_H,
                 n_months = uniqueN(fread(BT_DATA)$ym),
                 months_range = range(fread(BT_DATA)$ym),
                 tracks = unname(tools::md5sum(BT_DATA)),     # new IBTrACS -> B looks again
                 imerg = file_md5(IMERG_MANIFEST))            # new IMERG files -> idem
)

run_stage(
  "C", "C_rain_measures.R",
  outputs = c(PANEL_CSV, CATALOG_CSV),
  params  = list(thr_mm = THR_MM, thr_window = THR_WINDOW_H,
                 cat_scale = CAT_SCALE, time_var = TIME_VAR, 
                 radius_km = RADIUS_KM, weight = WEIGHT_LABELS,
                 flood_in = FLOOD_IN, hub = HUBS, years = c(FY,LY),
                 rain_window = RAIN_WINDOWS, panel_windows = PANEL_WINDOWS,
                 region = REGION, ret_period = RETURN_PERIOD)
)

run_stage(
  "D", "D_total_accum.R",
  outputs = c(PANEL_CONTROL_RDS, CATALOG_CONTROL_CSV),
  params  = list(time_var = TIME_VAR, weight = WEIGHT_LABELS,
                 flood_in = FLOOD_IN, hub = HUBS, years = c(FY, LY),
                 region = REGION, ret_period = RETURN_PERIOD,
                 imerg = IMERG_DIR, imerg_files = file_md5(IMERG_MANIFEST),
                 n_imerg = length(list.files(IMERG_DIR, pattern = "\\.nc4$")))
)



