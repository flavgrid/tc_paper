rm(list = ls()); gc()

# ============================================================================
# run_descriptives.R : descriptive figures and tables (paper set)
# ----------------------------------------------------------------------------
# Needs the raw data and the outputs of the wind and rain pipelines
# (output/wind_field, output/rain_field, data/generated).
#
#   A_track_density.R   data: storms per year passing near each grid point
#   F2_map_ph.R         map of the Philippine grid points
#   F3_latitude.R       Philippine grid points against latitude
#   F4_regions.R        storms that passed each region over the whole period
#   F5 / F6             wind / rain classes by calendar month, Luzon - Visayas - Mindanao
#   F7                  F5 and F6 together (+ F7a / F7b: the two rows alone)
#   F8                  wind class x rain class of the same region-month: bars, heatmap, table
#   M2-M4               one month (MONTH_WIND): wind field, region values, region classes
#   M6-M8, M6alt        one month (MONTH_RAIN): rain field, region values, region classes
#   M9                  table: West Pacific storms of the month and their effect
#   M11                 tables: region values and classes of the wind and rain months
#
# Every saved figure is listed with its description in FIG_DIR/figure_list.csv
# (and figure_list.md), updated at each run.
#
# All settings are here. Each figure has its own option list.
# ============================================================================

library(data.table)
library(terra)
library(sf)
library(ggplot2)

# ============================================================================
# PATHS
# ============================================================================
source("config.R")                     # ROOT, DIR_RAW, ...
DIR_FILES <- file.path(CODE_DIR, "05_descriptives")
FIG_DIR   <- file.path(ROOT, "output/descriptives")
DATA_DIR  <- file.path(FIG_DIR, "data")
for (d in c(FIG_DIR, DATA_DIR)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# IBTRACS_CSV is set in config.R (IBTrACS version in config_data.R)
PH_SHP      <- file.path(DIR_RAW, "shp/shp cut")      # Philippine borders
PH_FIELD    <- "shape1"                                # region name in the shapefile

# -- event figures (E scripts): outputs of the wind and rain pipelines -------------
EST_DIR       <- file.path(ROOT, "est_inputs")
WIND_RDS      <- file.path(ROOT, "output/wind_field/windfield_estimation.RDS")
PANEL_WIND    <- file.path(EST_DIR, "panel_wind.csv")
PANEL_RAIN    <- file.path(EST_DIR, "panel_rain.csv")
BT_RAIN       <- file.path(ROOT, "data/generated/bt_data_rain.csv")   # 30-min tracks + IMERG files
RAIN_GRID_RDS <- file.path(ROOT, "output/rain_field/imerg_grid.RDS")
WIND_GRID     <- list(lon_min = 115, lon_max = 130, lat_min = 4, lat_max = 22, res = 0.1)  # as run_wind.R
RAIN_RADIUS_KM <- 500                                                  # as run_rain.R
STORM_CSV     <- file.path(ROOT, "output/wind_field/storm_dt.csv")    # storm x region (wind C)
RAIN_MGRID    <- file.path(ROOT, "output/rain_field/monthly_grids")   # monthly rain grids (rain B)

# ============================================================================
# DATA (A_track_density.R)
# ============================================================================
FY <- SAMPLE$FY; LY <- SAMPLE$LY   # config_data.R

# Philippine Area of Responsibility (lon, lat), closed ring.
# Only storms with at least one best-track fix inside it are used.
PAR_COORDS <- matrix(c(120, 25,  135, 25,  135, 5,  115, 5,
                       115, 15,  120, 21,  120, 25), ncol = 2, byrow = TRUE)

GRID      <- list(lon_min = 110, lon_max = 135, lat_min = 3, lat_max = 25, res = 0.1)
RADIUS_KM <- 100      # a storm passes a grid point when its centre comes this close
DT_HOURS  <- 0.25     # track interpolation step
MIN_COVER <- 0        # Philippine grid point: share of the cell inside the borders
                      # 0 = any part of the cell (all grid points touching land);
                      # 0.5 = majority of the cell

OVERWRITE_DATA <- FALSE   # TRUE recomputes the grid even if the file exists

# ============================================================================
# FIGURES
# ============================================================================
FIG_FORMATS <- c("png", "pdf")
SHOW_TITLES <- FALSE      # titles go in the LaTeX captions (TRUE to draw them)

# Legends of the Philippine maps: under the map, colour bar for values
LEGEND <- list(position = "bottom", bar_width = 6, bar_height = 0.35,   # cm
               class_ranges = FALSE,     # class maps: print the ranges next to TS, STS, ...
               show_none = TRUE)         # class maps: show "None" (white) in the legend

# versions: "colour", "grey", or both. One file per version.

FIG1 <- list(                      # F1: whole grid
  versions  = c("colour", "grey"),
  palette   = "inferno",           # viridis option: "inferno", "rocket", "magma", "viridis", ...
  direction = 1,                   # 1: dark = few storms; -1 reverses
  show_par  = FALSE,               # draw the PAR boundary
  width = 8, height = 7.5
)

FIG2 <- list(                      # F2: Philippine grid points only
  versions  = c("colour"),
  palette   = "inferno",
  direction = 1,
  clip      = TRUE,                # cut the grid cells along the borders (clean coastline)
  width = 6, height = 8
)

FIG3 <- list(                      # F3: Philippine grid points against latitude
  versions     = c("grey"),
  point_colour = "#b2182b",        # colour version
  point_size   = 1.2,
  fit          = "none",           # "none", "lm" (straight line) or "loess" (smooth curve)
  fit_se       = FALSE,            # confidence band around the fit
  width = 7, height = 5
)

FIG4 <- list(                      # F4: storms that passed each region over the whole period
  versions  = c("colour"),
  types     = c("map"),            # "map", "bars" or both
  palette   = "inferno",           # map colour scale
  direction = -1,                  # -1: dark = many storms
  bar_colour = "#b2182b",          # bars, colour version
  labels    = TRUE,                # print the number on each region / bar
  width_map = 6, height_map = 8,
  width_bars = 7, height_bars = 6
)

# ============================================================================
# CLASSES - used by every class figure and table (F5-F9, M4, M8, M11, M12, E5, E6)
# ============================================================================
# PAGASA thresholds are 10-min winds. The wind pipeline now converts the model
# winds to 10-min (run_wind.R: WIND_10MIN = TRUE), so the thresholds are used as
# they are: keep WIND_UNIT_FACTOR = 1. (With 1-min winds, 1 / 0.88 would convert them.)
WIND_UNIT_FACTOR <- 1
WIND_BASIS <- "10-min sustained"   # quoted in the table notes
WIND_4 <- list(breaks = c(17.5, 24.2, 32.5, 51) * WIND_UNIT_FACTOR,      # m/s
               labels = c("TS", "STS", "TY", "STY"))
RAIN_4 <- list(breaks = c(50, 100, 200, 300),                            # mm in 24 h
               labels = c("Moderate", "Heavy", "Intense", "Torrential"))
WIND_BELOW <- "Below TS"     # storm wind under the first threshold (grey)
RAIN_BELOW <- "Light"        # TC rain under the first threshold (grey)

# -- F5-F6: seasonal bars by island group -------------------------------------------
ISLAND_GROUPS <- list(                     # region names as in the shapefile / panels
  Luzon    = c("NCR", "CAR", "Ilocos Region", "Cagayan Valley", "Central Luzon",
               "Calabarzon", "Mimaropa", "Bicol Region"),
  Visayas  = c("Western Visayas", "Central Visayas", "Eastern Visayas", "Negros Island Region"),
  Mindanao = c("Zamboanga Peninsula", "Northern Mindanao", "Davao Region", "Soccsksargen",
               "Caraga", "ARMM", "BARMM")
)
SEASON <- list(
  unit     = "region_mean", # "region_mean": average frequency per region - region-months in each
                          #   class that month, per region of the island group and per year
                          #   (panel values, fast; what the regressions use)
                          # "storms": storms per year in each class, each storm once per island
                          #   group (slow for rain the first time: every storm's IMERG frames)
                          # "group": years in which the island group reached the class (highest
                          #   class counted); "region": regions in the class per month
  y        = "years",     # "group" only: "years" = number of years out of 25; "percent" = % of years
  per_year = FALSE,       # "region_mean": FALSE = events per region over FY..LY; TRUE = per region and year
  panel_gap = 3,          # space between the island-group panels (lines)
  versions = c("colour"),
  width = 11, height = 4.5,
  schemes = list(
    main = list(wind = WIND_4, rain = RAIN_4),
    two  = list(wind = list(breaks = c(17.5, 32.5) * WIND_UNIT_FACTOR,                  # rain as main
                            labels = c("TS-STS", "TY-STY"))),
    weak = list(wind = WIND_4, wind_below = WIND_BELOW,
                rain = RAIN_4, rain_below = RAIN_BELOW)
  )
)

SEASON_BOTH <- list(                       # F7: wind and rain together (2 rows x 3 island groups)
  scheme   = "main",                       # one of SEASON$schemes ("main", "two", "weak")
  shared_y = TRUE,                         # same y-axis for wind and rain
  separate = TRUE,                         # also F7a (wind) and F7b (rain) alone, same y-axis
  width = 10, height = 6.5,
  width_single = 10, height_single = 3.6
)

# -- F8: wind class x rain class of the same region-month ---------------------------
CROSS <- list(
  wind = WIND_4, wind_below = WIND_BELOW,
  rain = RAIN_4, rain_below = RAIN_BELOW,
  include_none_none = TRUE,       # FALSE: keep only region-months with some TC wind or TC rain
  table_shares = FALSE,            # LaTeX table: counts only (TRUE adds row / column shares in brackets)
  versions = c("colour"),
  width_single = 6.5, height = 5
)

# -- F9: cross tables with finer classes (region-months and independent months) -----
CROSS4 <- list(
  name = "4cls",                                   # used in the file names
  wind = WIND_4, wind_below = WIND_BELOW,
  rain = RAIN_4, rain_below = RAIN_BELOW
)

# -- F10: cross tables for every class set, level and sample -------------------------
CROSS_SETS <- list(
  `4cls`  = list(wind = WIND_4, wind_below = WIND_BELOW, rain = RAIN_4, rain_below = RAIN_BELOW),
  `2wind` = list(wind = list(breaks = c(17.5, 32.5) * WIND_UNIT_FACTOR, labels = c("TS-STS", "TY-STY")),
                 wind_below = WIND_BELOW, rain = RAIN_4, rain_below = RAIN_BELOW),
  `3cls`  = list(wind = list(breaks = c(17.5, 24.2, 32.5) * WIND_UNIT_FACTOR, labels = c("TS", "STS", "TY-STY")),
                 wind_below = WIND_BELOW,
                 rain = list(breaks = c(50, 100, 200), labels = c("Moderate", "Intense", "Torrential")),
                 rain_below = RAIN_BELOW)
)

# -- E1-E6: one event, wind and rain ---------------------------------------------
EVENT <- list(
  name   = "HAIYAN", season = 2013,  # IBTrACS (international) name and season
  sid    = NULL,                     # or an IBTrACS SID, e.g. "2013306N07162" (unnamed storms)
  year   = 2013, month = 11,         # panel month shown in the region maps
  extent = "ph",                     # "ph": Philippines; "grid": the whole model grid
  clip   = TRUE,                     # E1, E3: grid cells cut along the borders (as F2)
  region_source = "event",           # E2, E4-E6: "event" = this storm only, from E1 / E3;
                                     #   "panel" = the panel's month value (all storms of the month)
  region_stat   = "max",             # "event" only: "max" (as the panel) or a quantile, e.g. 0.9
  versions = c("colour", "grey"),
  width = 6, height = 8
)

TRACK_STYLE <- list(                 # the storm track drawn on every E figure
  show      = TRUE,
  colour    = "grey40",              # e.g. "black"
  linetype  = "dashed",              # e.g. "solid"
  linewidth = 0.5
)

WIND_SCALE <- list(palette = "rocket", direction = -1, limits = NULL)   # limits: NULL or c(0, 80)
RAIN_SCALE <- list(palette = "mako",   direction = -1, limits = NULL)
RAIN_CAP   <- list(max = 300, step = 50)   # M6alt: fixed scale 0-300 mm, above 300 = top colour

# M14: wind / rain fields coloured only above a threshold (one pair of maps each)
THRESH_MAPS <- list(
  low  = list(wind = 17.5, rain = 50),
  high = list(wind = 24.2, rain = 100)
)
THRESH_STYLE <- list(scale_from = "threshold",   # colour scale starts at the threshold ("zero": at 0)
                     below_fill = "white")       # land below the threshold (e.g. "grey92")

RAIN_VAR <- "rmax24"                 # rain panel column for E4 / E6 / M7 / M8 (24-h maximum, wettest cell)

# -- M0-M11: one month, storm by storm and as the panel sees it --------------------
# Wind figures (M1-M4) and rain figures (M5-M8) each use their own month. Both are
# single-storm months (M0): one storm gives the month its wind and its rain.
MONTH_WIND <- list(
  year = 2021, month = 12,           # Rai (Odette), super typhoon across the Visayas
  min_wind = 17.5,                   # storms of the month: regional peak wind at least this (m/s)
  sids     = NULL,                   # or a vector of IBTrACS SIDs to choose the storms by hand
  versions = c("colour"),
  width = 6, height = 8,             # single maps
  width_facets = 11, height_facets = 7   # one panel per storm
)
MONTH_RAIN <- modifyList(MONTH_WIND, list(
  year = 2008, month = 6             # Fengshen (Frank), Panay floods
))
MONTH <- MONTH_WIND                  # default for scripts that use one month

# -- M12: one storm, two footprints ---------------------------------------------------
# A single-storm month where wind and rain hit different regions (M12 ranks them).
MONTH_BOTH <- MONTH_WIND
AGREE <- list(wind = WIND_4$breaks[2], rain = RAIN_4$breaks[2])   # "strong": STS or more; Heavy or more
M12 <- list(width = 14, height = 7)

# -- M13: the same figures for several single-storm months --------------------------
BATCH <- list(
  months  = list(c(2011, 8),     # Nanmadol (Mina)
                 c(2010, 10),    # Megi (Juan)
                 c(2021, 12)),   # Rai (Odette)
  scripts = c("M2_wind_month", "M6_rain_month", "M6alt_rain_month",
              "M4_wind_class", "M8_rain_class", "M14_field_threshold")
)
M0_TOP <- 15                         # M0: number of months listed

# -- M10: storms of a month and their rain bands ------------------------------------
BANDS <- list(
  year = 2020, month = 11,
  versions   = c("colour"),
  palette    = "Set1",                 # RColorBrewer qualitative palette, one colour per storm
  band_alpha = 0.18,                   # transparency of the bands
  rain_underlay = FALSE,               # TRUE: the month's rain field in grey underneath
  xlim = c(112, 132), ylim = c(2, 24), # map window (bands extend far into the sea)
  width = 7, height = 8
)

WIND_CLASSES <- WIND_4               # class maps (E5, M4, M12) and tables (M11); see CLASSES
RAIN_CLASSES <- RAIN_4               # (E6, M8, M12, M11)

# ============================================================================
# RUN
# ============================================================================
# Paper set (locked): F2 colour, F3 grey, F4 map colour; M2-M4 for MONTH_WIND,
# M6-M8 for MONTH_RAIN (colour); M9 and M11 tables. Switch the others on when needed.
RUN <- c(A_track_density   = TRUE,   # data for F2-F4 (skipped when up to date)
         F2_map_ph         = TRUE,
         F3_latitude       = TRUE,
         F4_regions        = TRUE,
         M2_wind_month     = TRUE,   # wind field of MONTH_WIND        (appendix fig1)
         M3_wind_region    = TRUE,
         M4_wind_class     = TRUE,   # region wind classes             (appendix fig3_b)
         M6_rain_month     = TRUE,   # rain field of MONTH_RAIN        (appendix fig2)
         M6alt_rain_month  = TRUE,   # M6 with the scale capped at RAIN_CAP
         M7_rain_region    = TRUE,
         M8_rain_class     = TRUE,   # region rain classes             (appendix fig4_b)
         M9_month_storms   = TRUE,   # table: storms of the month
         M11_region_values = TRUE,   # tables: region values and classes
         F5_season_wind    = TRUE,
         F6_season_rain    = TRUE,
         F7_season_both    = TRUE,   # season x island group           (appendix figa/figb_bar_b)
         F8_wind_rain_cross = TRUE)  # wind class x rain class         (appendix cross table)

source(file.path(DIR_FILES, "fn-&-descriptives.R"))

for (s in names(RUN)[RUN]) {
  cat(sprintf("\n==== %s ====\n", s))
  source(file.path(DIR_FILES, paste0(s, ".R")), local = new.env(parent = globalenv()))
}
cat("\nFigures in:", FIG_DIR, "\n")


