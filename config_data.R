# ============================================================================
# config_data.R : data vintage, the ONLY file to edit when the data is updated
# ----------------------------------------------------------------------------
# Sourced by config.R, so every script sees these objects.
#
# To refresh the paper with newer data:
#   1. move SAMPLE$LY / SAMPLE$LP to the new last month;
#   2. source("update_data.R")   (downloads, on your machine; idempotent);
#   3. read the status table it prints: it says which month each source
#      reaches and whether SAMPLE fits;
#   4. in run_all.R set wind/rain to TRUE once, then source("run_all.R").
# ============================================================================

# -- 1. Estimation sample (first/last year and month) ------------------------
# Used by the wind and rain builds (panel calendar) and by every estimation
# script. The CPI files are written from CPI$first_year to the last month
# PSA publishes, whatever SAMPLE says.
SAMPLE <- list(FY = 2000, FP = 1,
               LY = 2026, LP = 11)

# -- 2. IBTrACS -----------------------------------------------------------------
# NCEI publishes one CSV per subset; the file is replaced in place every few
# days. DL_ibtracs.R re-downloads it only when the server copy is newer than
# yours (and archives the old one). Bump `version` when NCEI releases v04r02
# or later: the script warns you when a newer version folder exists.
IBTRACS <- list(
  version  = "v04r01",
  subset   = "ALL",          # ALL, WP, last3years, ... (the code needs WP storms)
  base_url = "https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs"
)

# -- 3. PSA OpenStat CPI ----------------------------------------------------------
# geography:
#   "old17" : the 17 regions of the paper. PSA's old-geography tables stop in
#             Dec 2025; later months are rebuilt from the new tables by putting
#             Negros Occidental + Bacolod back into Western Visayas and Negros
#             Oriental + Siquijor back into Central Visayas (PSA 2018 weights),
#             chain-linked at the last month of the old tables.
#   "new18" : PSA's new geography, with the Negros Island Region (NIR) as an
#             18th region, from CPI$first_year on. The wind/rain shocks then
#             need an 18-region shapefile (REGION in run_wind.R / run_rain.R).
# Both are always built under data/generated/cpi/<geography>/; `geography`
# picks the one copied into est_inputs/.
CPI <- list(
  geography  = "old17",
  first_year = 2000,
  api        = "https://openstat.psa.gov.ph/PXWeb/api/v1/en",
  # PXWeb folders; tables are found inside them by title (ids as fallback).
  folder_old = "DB/2M/PI/CPI/2018",       # 2018=100, old geographic code
  folder_new = "DB/2M/PI/CPI/2018NEW",    # 2018=100, new geographic code (NIR)
  tables = list(
    current = list(title = "^Consumer Price Index for All Income Households by Commodity Group \\(2018=100\\): January 2018",
                   id_old = "0012M4ACP09.px", id_new = "0012M4ACP22.px"),
    back    = list(title = "^Consumer Price Index for All Income Households by Commodity Group \\(2018=100\\): January 1994.*Backcasted",
                   id_old = "0012M4ACP15.px", id_new = "0012M4ACP28.px"),
    weights = list(title = "^Weights by Commodity Group for Consumer Price Index",
                   id_old = "0012M4ACP12.px", id_new = "0012M4ACP25.px")
  ),
  cell_limit = 20000,       # max cells per API request (queries are chunked)
  write_est_inputs = TRUE,  # copy the chosen geography into est_inputs/
  max_overlap_diff = 0.15   # warn if the Negros re-aggregation misses the
                            # published old-geography index by more (index pts)
)

# -- 4. IMERG half-hourly (NASA GES DISC, needs an Earthdata login) -----------
# Final run (GPM_3IMERGHH) is the paper's source. It lags by months (in Dec
# 2026 it ended in Sep 2025). With late_fill = TRUE the months Final does not
# cover yet are filled with the Late run (GPM_3IMERGHHL); every later run of
# DL_imerg.R swaps those files for Final ones as soon as NASA publishes them,
# and the rain build re-does the months that changed.
IMERG <- list(
  final     = "GPM_3IMERGHH",
  late      = "GPM_3IMERGHHL",
  version   = "07",
  late_fill = TRUE,
  # OPeNDAP server and spatial subset (same box as the 2000-2024 files:
  # lon 114.0-127.1E, lat 4.4-22.0N on the 0.1 deg grid, [time][lon][lat]).
  opendap   = "https://gpm1.gesdisc.eosdis.nasa.gov/opendap/GPM_L3",
  subset    = "precipitationQualityIndex[0:0][2940:3070][944:1119],lat_bnds[944:1119][0:1],precipitation[0:0][2940:3070][944:1119],lon_bnds[2940:3070][0:1],time,lon[2940:3070],lat[944:1119],latv,lonv",
  cmr       = "https://cmr.earthdata.nasa.gov/search/granules.json",
  netrc     = file.path(Sys.getenv("USERPROFILE", path.expand("~")),
                        if (.Platform$OS.type == "windows") "_netrc" else ".netrc"),
  check_existing = FALSE    # TRUE: also re-open every local file to check it
)
