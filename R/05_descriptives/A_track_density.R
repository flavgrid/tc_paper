# =============================================================================
# A_track_density.R
# -----------------------------------------------------------------------------
# Storms per year passing near each grid point.
#   - IBTrACS West Pacific storms FY..LY with at least one fix inside the PAR
#   - each track interpolated every DT_HOURS (spline for the position)
#   - a storm passes a grid point when its centre comes within RADIUS_KM;
#     each storm counts once per grid point
#   - cover = share of the grid cell inside the Philippine borders;
#     Philippine grid point (ph) = cover > 0 if MIN_COVER = 0, else cover >= MIN_COVER
# Output: CELLS_CSV (cell, lon, lat, n_storms, storms_per_year, cover, ph)
# Recomputed only if the file is missing, a data parameter changed, or
# OVERWRITE_DATA = TRUE.
# =============================================================================

params_now  <- list(FY = FY, LY = LY, PAR = PAR_COORDS, GRID = GRID, RADIUS_KM = RADIUS_KM,
                    DT_HOURS = DT_HOURS, MIN_COVER = MIN_COVER, PH_SHP = PH_SHP, PH_FIELD = PH_FIELD)
params_file <- sub("\\.csv$", "_params.rds", CELLS_CSV)
up_to_date  <- all(file.exists(c(CELLS_CSV, HITS_RDS, REGIONS_RDS, params_file))) &&
               identical(readRDS(params_file), params_now)

if (up_to_date && !OVERWRITE_DATA) {
  cat("Grid data up to date:", CELLS_CSV, "\n")
} else {

  N_YEARS <- LY - FY + 1
  g <- make_grid(GRID)

  # ---------------------------------------------------------------------------
  # Best tracks
  # ---------------------------------------------------------------------------
  ibt <- fread(IBTRACS_CSV, select = c("SID", "BASIN", "SEASON", "ISO_TIME", "LAT", "LON"))
  ibt <- ibt[BASIN == "WP"]
  ibt[, SEASON := suppressWarnings(as.numeric(SEASON))]
  ibt <- ibt[SEASON %in% FY:LY]
  ibt[, `:=`(lat = suppressWarnings(as.numeric(LAT)),
             lon = suppressWarnings(as.numeric(LON)),
             t   = as.POSIXct(ISO_TIME, tz = "UTC"))]
  ibt <- ibt[!is.na(lat) & !is.na(lon) & !is.na(t)]
  ibt[lon < 0, lon := lon + 360]
  ibt <- unique(ibt, by = c("SID", "t"))
  setorder(ibt, SID, t)

  # storms entering the PAR (planar test: the PAR edges follow lon/lat lines)
  pts <- st_as_sf(ibt, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  s2  <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
  in_par <- suppressMessages(lengths(st_intersects(pts, par_sf())) > 0)
  suppressMessages(sf_use_s2(s2))
  par_ids <- unique(ibt$SID[in_par])
  tracks  <- split(ibt[SID %in% par_ids, .(SID, t, lat, lon)], by = "SID")
  cat(sprintf("Storms entering the PAR, %d-%d: %d\n", FY, LY, length(tracks)))

  # ---------------------------------------------------------------------------
  # Grid points within RADIUS_KM of each interpolated track
  # ---------------------------------------------------------------------------
  win_r <- ceiling(RADIUS_KM / 111.2 / g$res)
  win_c <- ceiling(RADIUS_KM / (111.2 * cos((max(abs(g$lats)) + 2) * pi / 180)) / g$res)
  off   <- CJ(dr = -win_r:win_r, dc = -win_c:win_c)
  pad   <- (max(win_r, win_c) + 1) * g$res

  hits <- rbindlist(lapply(tracks, function(s) {
    if (nrow(s) < 2) return(NULL)
    h  <- as.numeric(difftime(s$t, s$t[1], units = "hours"))
    tn <- seq(0, max(h), by = DT_HOURS)
    if (length(h) >= 4) {
      la <- splinefun(h, s$lat, method = "natural")(tn)
      lo <- splinefun(h, s$lon, method = "natural")(tn)
    } else {
      la <- approx(h, s$lat, xout = tn)$y
      lo <- approx(h, s$lon, xout = tn)$y
    }
    keep <- la >= GRID$lat_min - pad & la <= GRID$lat_max + pad &
            lo >= GRID$lon_min - pad & lo <= GRID$lon_max + pad
    la <- la[keep]; lo <- lo[keep]
    if (!length(la)) return(NULL)

    p  <- rep(seq_along(la), each = nrow(off))
    ri <- round((la - GRID$lat_min) / g$res)[p] + 1L + off$dr
    ci <- round((lo - GRID$lon_min) / g$res)[p] + 1L + off$dc
    ok <- ri >= 1 & ri <= g$nlat & ci >= 1 & ci <= g$nlon
    p <- p[ok]; ri <- ri[ok]; ci <- ci[ok]
    near <- haversine(la[p], lo[p], g$lats[ri], g$lons[ci]) <= RADIUS_KM
    if (!any(near)) return(NULL)
    data.table(cell = unique((ci[near] - 1L) * g$nlat + ri[near]), SID = s$SID[1])
  }))

  # ---------------------------------------------------------------------------
  # Per grid point
  # ---------------------------------------------------------------------------
  cells <- data.table(cell = seq_len(g$nlat * g$nlon), lon = g$lon, lat = g$lat)
  cells[hits[, .N, by = cell], n_storms := i.N, on = "cell"]
  cells[is.na(n_storms), n_storms := 0L]
  cells[, storms_per_year := n_storms / N_YEARS]

  cells[, cover := cell_cover(g, ph_borders())]
  cells[, ph := if (MIN_COVER <= 0) cover > 0 else cover >= MIN_COVER]

  # grid points of each region: every cell with part of it inside the region
  # (a cell on a boundary belongs to both regions)
  borders <- ph_borders()
  borders$region <- borders[[PH_FIELD]]
  tmpl <- grid_template(g)
  memb <- rbindlist(lapply(unique(borders$region), function(rg) {
    r <- rasterize(aggregate(vect(borders[borders$region == rg, ])), tmpl,
                   cover = TRUE, background = 0)
    m <- as.matrix(r, wide = TRUE); m <- m[nrow(m):1, , drop = FALSE]
    cv <- as.vector(m); cv[is.na(cv)] <- 0
    data.table(cell = which(cv > 0), region = rg)
  }))

  fwrite(cells, CELLS_CSV)
  saveRDS(hits[, .(cell, SID)], HITS_RDS)
  saveRDS(memb, REGIONS_RDS)
  saveRDS(params_now, params_file)
  cat(sprintf("Grid points: %d, of which Philippine (%s): %d\n", nrow(cells),
              if (MIN_COVER <= 0) "any part inside" else sprintf(">= %.0f%% inside", 100 * MIN_COVER),
              sum(cells$ph)))
  cat("Saved", CELLS_CSV, "\n")
}
