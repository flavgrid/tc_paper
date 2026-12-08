# =============================================================================
# B_wind_estimation.R
# -----------------------------------------------------------------------------
# Runs the Tao (2026) wind model over every storm in BT_DATA, using the
# input cascade from fn-&-input_selection.R
#
# =============================================================================

KT_TO_MS <- 0.5144444

# ---------------------------------------------------------------------------
# LOAD + SELECT INPUTS (cascade applied once for the whole dataset)
# ---------------------------------------------------------------------------
data <- fread(BT_DATA)
data <- build_model_inputs(data,
                           tau = TAU,
                           rmax_tau = RMAX_TAU,
                           relevant_dist_km = REGION_DIST_KM,
                           prefer_ck22 = PREFER_CK22,
                           bias_adjust = BIAS_ADJUST)

# ---------------------------------------------------------------------------
# GRID + LAND
# ---------------------------------------------------------------------------
grid           <- create_grid(GRID_SPEC)
land_mask      <- create_land_mask(grid)
surface_factor <- create_surface_factor(land_mask, LAND_FRICTION)

GRID_DIM <- dim(grid$lat_grid)
THR_KEY  <- sprintf("%.4g", THR_GRID)

zero_mat <- function() matrix(0, GRID_DIM[1], GRID_DIM[2])

# ---------------------------------------------------------------------------
# MAIN LOOP
# ---------------------------------------------------------------------------
storm_ids   <- unique(data$id)
indices     <- vector("list", length(storm_ids)); names(indices) <- storm_ids
status_list <- vector("list", length(storm_ids)); names(status_list) <- storm_ids

for (sid in storm_ids) {
  cat("This is running the storm: ", sid, " !\n")
  storm_full <- data[id == sid]
  setorder(storm_full, datetime)
  headings_full <- compute_headings(storm_full$lat, storm_full$lon)
  keep <- storm_full$dist_phl_km_hull < REGION_DIST_KM
  storm <- storm_full[keep]
  headings <- headings_full[keep]
  
  if (nrow(storm) < 2) next
  footprint <- zero_mat()
  exposure  <- setNames(lapply(THR_GRID, function(x) zero_mat()), THR_KEY)
  # A already NA's out anything unusable (below threshold, no R34/Rmax,
  # unstable geometry) - the "why" lives in build_diagnostics(), not here.
  status_i  <- ifelse(!is.na(storm$R34_use_km) & !is.na(storm$Rmax_use_km),
                      "ok", "not_usable")
  
  for (i in seq_len(nrow(storm))) {
    if (status_i[i] != "ok") next
    
    profile <- run_wind_model(
      Vmax_1m_kt  = storm$vmax_ibt[i],
      Vtrans_kt   = storm$trans_sp_ibt[i],
      R34_mean_km = storm$R34_use_km[i],    # already azimuthal-mean km
      lat_deg     = storm$lat[i],
      Rmax_km     = storm$Rmax_use_km[i]
    )
    if (is.null(profile)) { status_i[i] <- "model_null"; next }
    
    wind_2d <- project_to_grid(
      profile     = profile,
      tc_lat      = storm$lat[i],
      tc_lon      = storm$lon[i],
      heading_rad = headings[i],
      vtrans_ms   = storm$trans_sp_ibt[i] * KT_TO_MS,
      grid        = grid
    ) * surface_factor * WIND_FACTOR
    
    footprint <- pmax(footprint, wind_2d)
    for (k in seq_along(THR_GRID))
      exposure[[k]] <- exposure[[k]] + pmax(0, wind_2d - THR_GRID[k])^3 * DT_HOURS
  }
  
  # --- sparsify: keep only cells the storm actually reached ------------------
  nz <- which(footprint > 0)
  
  if (length(nz) > 0L) {
    indices[[sid]] <- list(
      idx = nz,
      fp  = footprint[nz],
      edi = lapply(exposure, function(m) m[nz])
    )
  }
  status_list[[sid]] <- status_i
}

indices <- indices[!vapply(indices, is.null, logical(1))]

# Everything C needs to validate that this .RDS matches its own grid and THR.
attr(indices, "meta") <- list(
  sparse     = TRUE,
  dims       = GRID_DIM,
  grid_spec  = GRID_SPEC,
  thr_grid   = THR_GRID,
  thr_key    = THR_KEY,
  dt_hours   = DT_HOURS,
  friction   = LAND_FRICTION,
  wind_10min  = WIND_10MIN,
  wind_factor = WIND_FACTOR,
  created    = as.character(Sys.time())
)

# ---------------------------------------------------------------------------
# SAVE
# ---------------------------------------------------------------------------
saveRDS(indices, INDICES_RDS)
saveRDS(status_list, STATUS_RDS)
cat("\nSaved:\n ", INDICES_RDS, "\n ", STATUS_RDS, "\n")