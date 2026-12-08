# ============================================================================
# -- Loading local functions for this file only ------------------------------
# ============================================================================

{
  smooth_121_vec <- function(x, passes = 10) {
    for (i in seq_len(passes)) {
      n <- length(x)
      left  <- c(NA, x[1:(n - 1)])
      right <- c(x[2:n], NA)
      smoothable <- !is.na(left) & !is.na(x) & !is.na(right)
      x[smoothable] <- 0.25 * left[smoothable] + 0.50 * x[smoothable] + 0.25 * right[smoothable]
    }
    return(x)
  }
  
  # Claude function specified for the analysis
  interpolate_storm <- function(.SD, hours_col = "hours", vars) {
    
    h <- .SD[[hours_col]]
    t_new <- seq(min(h), max(h), by = DT_HOURS)    
    # Cubic spline for track
    out <- data.table(
      hours = t_new,
      lat   = splinefun(h, .SD$lat, method = "natural")(t_new),
      lon   = splinefun(h, .SD$lon, method = "natural")(t_new)
    )
    
    # Linear interpolation for everything else
    for (v in vars) {
      vals <- .SD[[v]]
      n_valid <- sum(!is.na(vals))
      
      if (n_valid < 2) {
        out[, (v) := NA_real_]
      } else {
        out[, (v) := approx(h, vals, xout = t_new, method = "linear")$y]
      }
    }
    out
  }
  
  capitalize <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
}

# ============================================================================
# -- 1. Prepare the IBTrACS base ------------------------------------------------
# ============================================================================
path <- IBTRACS_CSV   # set in run_all_wind.R
ibtracs <- fread(path)

#-----------------------------------------------------------------------------
# 1. Subset for the West Pacific Basin and after 2000 ------------------------
#-----------------------------------------------------------------------------
ibtracs <- ibtracs[BASIN == "WP"]
ibtracs[, SEASON := as.numeric(SEASON)]
ibtracs <- ibtracs[SEASON >= FY]

#-----------------------------------------------------------------------------
# 2. Select only relevant columns, ensure numeric class ----------------------
#-----------------------------------------------------------------------------
col <- c("SID", "SEASON", "NAME", "ISO_TIME", "LAT", "LON", 
         "LANDFALL", "TOKYO_WIND", "USA_WIND", "STORM_SPEED", 
         "USA_R34_NE", "USA_R34_SE", "USA_R34_SW", "USA_R34_NW",   
         "USA_RMW")

ibtracs <- ibtracs[, ..col]
num_cols <- c("SEASON", col[5:length(col)])
ibtracs[, (num_cols) := lapply(.SD, as.numeric), .SDcols = num_cols]

#-----------------------------------------------------------------------------
# 3. Select only relevant columns, ensure numeric class ----------------------
#-----------------------------------------------------------------------------
colnames <- c("id", "year", "name", "date", "lat", "lon",
              "lf", "jp_w", "usa_w", "storm_sp", 
              "usa_r34ne",  "usa_r34se",  "usa_r34sw",
              "usa_r34nw","usa_rmw")

colnames(ibtracs) <- colnames

#-----------------------------------------------------------------------------
# -- Keep the storms that have 1 point inside the desired coordinates --------
#-----------------------------------------------------------------------------

# The following parameters are already large enough so that we let them live 
# without possible adjustment
lat_min <- 3; lat_max = 28; lon_min = 110; lon_max = 135
storms_in_area <- unique(ibtracs[lat >= lat_min & lat <= lat_max & 
                                   lon >= lon_min & lon <= lon_max, id])

# Keep all records for those storms
ibt <- ibtracs[id %in% storms_in_area]
ibt[ , datetime := as.POSIXct(date, tz = "UTC")]
ibt[, name := capitalize(name)]
ibt[, year := year(datetime)]

# ============================================================================
# -- Create the R34 measure --------------------------------------------------
# ============================================================================

r34_cols <- c("usa_r34ne", "usa_r34se", "usa_r34sw", "usa_r34nw")
ibt[, `:=`(
  R34_mean = rowMeans(.SD,  na.rm = TRUE),
  R34_n    = rowSums(!is.na(.SD))
), .SDcols = r34_cols]

# Only 0, or 4, it just ensures NA_real_ instead of NaN
ibt[R34_n < 4, R34_mean := NA_real_] 

# ----------------------------------------------------------------------------
# Delete unecessary columns --------------------------------------------------
#-----------------------------------------------------------------------------
out <- c("R34_n", r34_cols)
ibt[, (out) := NULL]

# ----------------------------------------------------------------------------
# Avoid collision before merging ---------------------------------------------
#-----------------------------------------------------------------------------
setnames(ibt, c("lat", "lon"), c("lat.y", "lon.y"))


# ============================================================================
# -- 2. Prepare the Xu et al. dataset -------------------------------------------
# ============================================================================

# ----------------------------------------------------------------------------
# 1A. Load data --------------------------------------------------------------
# ----------------------------------------------------------------------------
path <- XU_CSV        # set in run_all_wind.R
xu <- fread(path)
xu[, V1 := NULL]
xu[, datetime := as.POSIXct(paste(year, month, day, hour), 
                            format="%Y %m %d %H", tz="UTC")]
xu[, name := capitalize(name)]

# ----------------------------------------------------------------------------
# 1B. Select above year 2000 -------------------------------------------------
# ----------------------------------------------------------------------------
xu <- xu[year >= 2000]

# ----------------------------------------------------------------------------
# 1C. Manual Adjustments -----------------------------------------------------
# ----------------------------------------------------------------------------
adjustments <- data.table(
  old = c("Not_named", "Gka", "Raim", "Madol", "Oraji:toraji"),
  new = c("Unnamed", "Nangka", "Rananim", "Nanmadol", "Toraji")
)
xu[adjustments, on = .(name = old), name := i.new]

# ----------------------------------------------------------------------------
# Avoid collision before merging ---------------------------------------------
#-----------------------------------------------------------------------------
setnames(xu, c("lat", "lon"), c("lat.x", "lon.x"))

#' No need to select the storms in the area, we are simply completing IBTrACS
#' Only IBTrACS events are necessary


# ----------------------------------------------------------------------------
# Clean Unused columns -------------------------------------------------------
#-----------------------------------------------------------------------------

# colnames(xu)

out <- c("nature", "pressure", "R50", "R64","land", "year")
xu[, (out) := NULL]

#==============================================================================
# 3. Merging steps -----------------------------------------------------------
#==============================================================================

# ----------------------------------------------------------------------------
# 3A. First merge ------------------------------------------------------------
# ----------------------------------------------------------------------------
common_data <- merge(xu, ibt, by = c("name", "datetime"), all.y = TRUE)


# ----------------------------------------------------------------------------
# 3B. Validating against distance --------------------------------------------
# ----------------------------------------------------------------------------
common_data[, dist_km := ifelse(is.na(lat.x), 0, 
                                distHaversine(
                                  matrix(c(lon.x, lat.x), ncol = 2), 
                                  matrix(c(lon.y, lat.y), ncol = 2)
                                ) / 1000)
]

# ----------------------------------------------------------------------------
# 3C. Keep only observations where the centers are within 200km of each other
# ----------------------------------------------------------------------------
data <- common_data[dist_km < 200]

# ----------------------------------------------------------------------------
# 3D. Remove any rows where the same storm might have duplicated timestamps 
# ----------------------------------------------------------------------------
#' (though usually not an issue with these datasets)

data <- unique(data, by = c("id", "datetime"))
data[, c("date", "lat.x", "lon.x", "dist_km") := NULL]

setnames(data, c("lat.y", "lon.y"), c("lat", "lon"))

#==============================================================================
# 4. Creating variables -------------------------------------------------------
#==============================================================================
# ----------------------------------------------------------------------------
# Rounding variables
# ----------------------------------------------------------------------------

data[, `:=`(lat = round(lat,2),
            lon = round(lon,2),
            vmax = round(vmax, 1),
            rmax = round(rmax, 1),
            R34 = round(R34, 1))]


#==============================================================================
# Distance from Land -------------------------------------------------------
#==============================================================================
shp <- st_read(LAND_SHP, quiet = TRUE)   # set in run_all_wind.R
phl <- shp[shp$colr_cd == "PHL",]

# -----------------------------------------------------------------------------
# Compute distances from land and from a large hull ---------------------------
# -----------------------------------------------------------------------------

ph_shape <- st_transform(phl, 4326)
ph_shape <- st_union(ph_shape)
typhoon_points <- st_as_sf(data, coords = c("lon", "lat"), crs = 4326)
distances <- st_distance(typhoon_points, ph_shape)
data[, dist_phl_km := as.numeric(distances) / 1000]

ph_proj <- st_transform(ph_shape, 32651)
points_proj <- st_transform(typhoon_points, 32651)
ph_filled <- st_buffer(st_buffer(ph_proj, dist = 100000), dist = -100000)
distances <- st_distance(points_proj, ph_filled)
data[, dist_phl_km_hull := as.numeric(distances) / 1000]

# -----------------------------------------------------------------------------
# Smooth the Xu et al. measures, noisy because of ML --------------------------
# -----------------------------------------------------------------------------

data <- data %>%
  group_by(id) %>%           # storm identifier in IBT.
  arrange(id, datetime) %>%
  mutate(
    R34_smooth = smooth_121_vec(R34, passes = passr34),
    rmax_smooth = smooth_121_vec(rmax, passes = passrm)
  ) %>%
  ungroup()

data <- setDT(data)
data[, number := NULL]
setorder(data, id, datetime)

#==============================================================================
# 5. Sub-select for relevant storms - inside a radius -------------------------
#==============================================================================

#' 1. Split storm into a list
#' 2. Check if any point is at a closer distance to land than "350" km
#' 3. Select the range for which this is applicable
#' Remark: time range is continuous, but points included may be further away from 350

setorder(data, id, datetime)
storm_list <- split(data, by = "id")
nlist <- list()
for(i in seq_along(storm_list)){
  sid <- names(storm_list)[i]
  tmp <- storm_list[[i]]
  
  if(any((tmp$dist_phl_km_hull < 350))){
    vec_idx <- which(350 - tmp$dist_phl_km_hull > 0)
    if(length(vec_idx) > 0){
      born_int <- min(vec_idx)
      born_ext <- max(vec_idx)
      range_tmp <- born_int:born_ext
      if(length(range_tmp) >= 3){
        nlist[[sid]] <- tmp[range_tmp,]
      }
    }
  }
}

data <- rbindlist(nlist) 


#==============================================================================
# 6. Select variables  --------------------------------------------------------
#==============================================================================
KT_TO_MS <- 0.5144444
cols_to_round <- c("dist_phl_km", "dist_phl_km_hull", "R34_smooth", "rmax_smooth")
data[, (cols_to_round) := lapply(.SD, round, 1), .SDcols = cols_to_round]


cols <- c("name", "id", "datetime",
          "lat", "lon",
          "rmax", "rmax_smooth", "usa_rmw",
          "vmax", "usa_w", "jp_w",
          "R34", "R34_mean", "R34_smooth", "storm_sp", 
          "dist_phl_km", "dist_phl_km_hull",  "lf",
          "year", "month", "day", "hour") 

data <- data[, ..cols]
data[, trans_ms := round(storm_sp * KT_TO_MS, 1)]
data[, vmax_1mkt := (vmax / 0.88) / KT_TO_MS]

#==============================================================================
# 7. Interpolation step -------------------------------------------------------
#==============================================================================

# - 3 hours window into 1 hour window

# -----------------------------------------------------------------------------
# - Define transformation -----------------------------------------------------
# -----------------------------------------------------------------------------

# - Cyclone Tracking variables (geolocation) are splined
spline_vars <- c("lat", "lon")

# - Exclude grouping/id vars and non-numeric ones
id_vars    <- c("id", "name", "year", "month", "day", "hour")
skip_vars  <- c(id_vars, "datetime","hours", spline_vars)

# - All other numeric variables: linear interpolation
linear_vars <- setdiff(
  names(data)[sapply(data, is.numeric)],
  skip_vars
)

# Create "hours" variable for interpolation (0, 3, 6, ..., end of event)
data[, hours := as.numeric(difftime(datetime, min(datetime), units = "hours")), by = .(id)]

# -----------------------------------------------------------------------------
# - Interpolate  --------------------------------------------------------------
# -----------------------------------------------------------------------------
dt_interp <- data[, interpolate_storm(.SD, vars = linear_vars), by = .(id, name),
                  .SDcols = c("hours", spline_vars, linear_vars)]
dt_interp[, datetime := min(data[id == .BY$id, datetime]) + hours * 3600, by = .(id)]
dt_interp[, `:=`(year  = year(datetime),
                 month = month(datetime),
                 day   = day(datetime))]
dt_interp[, is_original := FALSE]
dt_interp[data, on = .(id, hours), is_original := TRUE]
setnames(dt_interp, "hours", "hour")

#' Note that the "hours" variable is not giving the "hour" of the corresponding date
#' It renders the number of hours elapsed since the beginning of the event
 
cols <- setdiff(names(dt_interp)[sapply(dt_interp, is.numeric)], c("lat", "lon", "hour"))
dt_interp[, (cols) := lapply(.SD, round, 1), .SDcols = cols]

setnames(dt_interp,c("rmax", "rmax_smooth", "usa_rmw", "vmax", "usa_w", "jp_w", "R34",
                "R34_mean", "R34_smooth",
                "storm_sp", "vmax_1mkt"),
         c("rmax_xu", "rmax_sm_xu", "rmw_ibt", "vmax_xu", "vmax_ibt", "vmax_jma", "r34_xu",
           "r34_ibt", "r34_sm_xu", "trans_sp_ibt", "vmax_xu_kt"))

data <- dt_interp

fwrite(data, BT_DATA)
