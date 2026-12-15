# =============================================================================
# A_best_track_data_creation.R (rain)
# -----------------------------------------------------------------------------
# IBTrACS -> storms relevant to the Philippines -> 30-min interpolated track ->
# each position matched to the IMERG half-hourly file covering it.
#
# Output: BT_DATA
# =============================================================================

# -----------------------------------------------------------------------------
# -- functions ----------------------------------------------------------------
# -----------------------------------------------------------------------------
interpolate_track <- function(d) {
  if (nrow(d) < 2) return(d[, .(date, lat, lon)])
  
  times <- seq(min(d$date), max(d$date), by = "30 min")
  t_obs <- as.numeric(d$date)
  t_new <- as.numeric(times)
  data.table(date = times,
             lat  = splinefun(t_obs, d$lat, method = "natural")(t_new),
             lon  = splinefun(t_obs, d$lon, method = "natural")(t_new))
}
# -----------------------------------------------------------------------------

ibtracs <- fread(IBTRACS_CSV)
ibtracs <- ibtracs[BASIN == "WP"]
ibtracs[, SEASON := as.numeric(SEASON)]
ibtracs <- ibtracs[SEASON >= FY]

col <- c("SID", "SEASON", "NAME", "ISO_TIME", "LAT", "LON", "LANDFALL")
ibtracs <- ibtracs[, ..col]
setnames(ibtracs, c("id", "year", "name", "date", "lat", "lon", "lf"))
ibtracs[, (c("year", "lat", "lon", "lf")) := lapply(.SD, as.numeric),
        .SDcols = c("year", "lat", "lon", "lf")]

# -----------------------------------------------------------------------------
# 1. Storms with at least one position in the basin box
# -----------------------------------------------------------------------------
in_box <- with(BASIN_BOX,
               ibtracs[lat %between% c(lat_min, lat_max) &
                         lon %between% c(lon_min, lon_max), unique(id)])

ibt <- ibtracs[id %in% in_box]
ibt[, datetime := as.POSIXct(date, tz = "UTC")]
ibt[, name := capitalize(name)]
ibt[, year := year(datetime)]

# -----------------------------------------------------------------------------
# 2. Distance to land, and to a hole-filled hull of the archipelago
# -----------------------------------------------------------------------------
phl <- st_read(LAND_SHP, quiet = TRUE)
phl <- st_union(st_transform(phl[phl$colr_cd == "PHL", ], 4326))

pts <- st_as_sf(ibt, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
ibt[, dist_phl_km := as.numeric(st_distance(pts, phl)) / 1000]

hull <- st_buffer(st_buffer(st_transform(phl, 32651), 100000), -100000)
ibt[, dist_phl_km_hull := as.numeric(st_distance(st_transform(pts, 32651), hull)) / 1000]

# -----------------------------------------------------------------------------
# 3. Keep relevant storms, then trim each track to its relevant span
# -----------------------------------------------------------------------------
setorder(ibt, id, date)
storm_list <- split(ibt, by = "id")
nlist <- list()

for (i in seq_along(storm_list)) {
  sid <- names(storm_list)[i]
  tmp <- storm_list[[i]]
  
  vec_idx <- which(tmp$dist_phl_km_hull <= KEEP_NEAR_KM)
  if (length(vec_idx) >= 1) {
    range_tmp <- min(vec_idx):max(vec_idx)
    if (length(range_tmp) >= 3) nlist[[sid]] <- tmp[range_tmp, ]
  }
}

ibt <- rbindlist(nlist)

# -----------------------------------------------------------------------------
# 4. Interpolate each track to the IMERG timestep
# -----------------------------------------------------------------------------
track <- ibt[, interpolate_track(.SD), by = id, .SDcols = c("date", "lat", "lon")]

# Round to whole seconds. Every timestamp lands on an exact 30-min boundary, so
# this is lossless, and it protects the join below from POSIXct jitter.
track[, date := as.POSIXct(round(as.numeric(date)), origin = "1970-01-01", tz = "UTC")]

# -----------------------------------------------------------------------------
# 5. Match to IMERG files
# -----------------------------------------------------------------------------
files <- list.files(IMERG_DIR, pattern = "\\.nc4$", full.names = TRUE)

tiny <- sum(file.size(files) < 1000)
if (tiny > 0) warning(sprintf("%d IMERG files under 1 KB — likely failed downloads", tiny))

file_dt <- data.table(
  file = files,
  date = as.POSIXct(sub("IMERG_(\\d{8})_(\\d{6})\\.nc4", "\\1\\2", basename(files)),
                    format = "%Y%m%d%H%M%S", tz = "UTC")
)

matched <- merge(track, file_dt, by = "date", all.x = TRUE)

n_miss <- sum(is.na(matched$file))
cat(sprintf("Positions matched: %d   unmatched (dropped): %d\n",
            sum(!is.na(matched$file)), n_miss))
if (n_miss > 0) {
  gap <- matched[is.na(file), .N, by = .(ym = format(date, "%Y-%m"))][order(-N)]
  cat("Months with missing IMERG coverage:\n"); print(head(gap, 10))
}
matched <- matched[!is.na(file)]

matched[, ym := format(date, "%Y-%m")]
setorder(matched, date, id)

cat(sprintf("Months with TC activity: %d\n", uniqueN(matched$ym)))
# Keep the previous tracks until B has compared them month by month (B deletes
# the copy once it is done), so months whose tracks moved get rebuilt.
if (file.exists(BT_DATA) && !file.exists(BT_DATA_PREV)) file.copy(BT_DATA, BT_DATA_PREV)
fwrite(matched, BT_DATA)
cat("Saved:", BT_DATA, "\n")