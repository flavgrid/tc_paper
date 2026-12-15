# =============================================================================
# B_month_grids.R
# -----------------------------------------------------------------------------
# One sparse rain grid per calendar month, attributing to the TC only the rain
# falling within RADIUS_KM of a centre. 
# =============================================================================

# -----------------------------------------------------------------------------
# -- functions ----------------------------------------------------------------
# -----------------------------------------------------------------------------
zero_mat <- function() matrix(0, nlat, nlon)
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# Read one frame, masked to within RADIUS_KM of any active centre
# -----------------------------------------------------------------------------
read_frame <- function(rows) {
  if (!nrow(rows)) return(zero_mat())
  
  nc <- nc_open(rows$file[1])
  p  <- ncvar_get(nc, "precipitation")
  nc_close(nc)
  p[p < 0] <- NA                                   # IMERG fill value
  
  dmin <- matrix(Inf, nlat, nlon)
  for (k in seq_len(nrow(rows))) {
    dlat <- (lat_grid - rows$lat[k]) * pi / 180
    dlon <- (lon_grid - rows$lon[k]) * pi / 180
    a <- sin(dlat / 2)^2 +
      cos(rows$lat[k] * pi / 180) * cos(lat_grid * pi / 180) * sin(dlon / 2)^2
    dmin <- pmin(dmin, 6371 * 2 * atan2(sqrt(a), sqrt(1 - a)))
  }
  p[dmin > RADIUS_KM] <- NA
  
  p[is.na(p)] <- 0     # outside the swath, or a retrieval gap: treated as no rain
  p
}
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------

matched <- fread(BT_DATA)
matched[, date := as.POSIXct(date, tz = "UTC")]
setkey(matched, date)

# -----------------------------------------------------------------------------
# GRID — read once from the first file, then persisted for stage C
# -----------------------------------------------------------------------------
nc    <- nc_open(matched$file[1])
lat   <- ncvar_get(nc, "lat")
lon   <- ncvar_get(nc, "lon")
probe <- ncvar_get(nc, "precipitation")
nc_close(nc)

nlat <- length(lat); nlon <- length(lon)

stopifnot(identical(dim(probe), c(nlat, nlon)))

RES_DEG  <- abs(lon[2] - lon[1])
lon_grid <- matrix(lon, nrow = nlat, ncol = nlon, byrow = TRUE)
lat_grid <- matrix(lat, nrow = nlat, ncol = nlon, byrow = FALSE)

saveRDS(list(lat = lat, lon = lon, nlat = nlat, nlon = nlon, res = RES_DEG),
             GRID_RDS)


# ============================================================================

DT_H     <- 1/2                                    # 30 min from IMERG        
N_RING <- as.integer(RAIN_WINDOWS / DT_H)          # frames per window

# -----------------------------------------------------------------------------
# MAIN LOOP — one file per calendar month
# -----------------------------------------------------------------------------
months <- sort(unique(matched$ym))

# -----------------------------------------------------------------------------
# Which months to (re)build. A month's fingerprint = its track positions,
# warm-up hours included, the stage parameters, and the IMERG run (Final/Late)
# of its files and of the month before. A grid is rebuilt when it is missing
# or its fingerprint changed; grids of months that no longer have TC activity
# are deleted.
# -----------------------------------------------------------------------------
tags <- imerg_month_tags()
prev_month <- function(ym) format(seq(as.Date(paste0(ym, "-01")), by = "-1 month", length.out = 2)[2], "%Y-%m")
track_fp <- function(tr, ym) {
  m_start <- as.POSIXct(paste0(ym, "-01 00:00:00"), tz = "UTC")
  m_end   <- seq(m_start, by = "1 month", length.out = 2)[2]
  r <- tr[date >= m_start - WARMUP_H * 3600 & date < m_end]
  digest_chr(c(paste(format(r$date, "%Y%m%d%H%M"), r$id, round(r$lat, 4), round(r$lon, 4)),
               RADIUS_KM, RAIN_WINDOWS, WARMUP_H))
}
month_fp <- function(m) {
  it <- paste(sort(tags$imerg_tag[tags$ym %in% c(m, prev_month(m))]), collapse = "|")
  paste(track_fp(matched, m), if (nzchar(it)) it else "legacy", sep = "/")
}
stored <- read_month_inputs(OUT_MGRID)
prev <- if (file.exists(BT_DATA_PREV)) {
  p <- fread(BT_DATA_PREV); p[, date := as.POSIXct(date, tz = "UTC")]; p
} else NULL

orphans <- setdiff(sub("^precip_(.*)\\.rds$", "\\1", list.files(OUT_MGRID, pattern = "^precip_.*\\.rds$")), months)
if (length(orphans)) {
  cat("Months without TC activity any more, grids removed:", paste(orphans, collapse = ", "), "\n")
  unlink(file.path(OUT_MGRID, sprintf("precip_%s.rds", orphans)))
}

for (this_ym in months) {
  out_f <- file.path(OUT_MGRID, sprintf("precip_%s.rds", this_ym))
  fp    <- month_fp(this_ym)
  old   <- stored[ym == this_ym, fingerprint]
  if (!REBUILD_ALL_MONTHS) {
    if (length(old) && identical(old, fp)) next                    # unchanged (grid or known empty)
    if (!length(old) && file.exists(out_f)) {                      # grid built before fingerprints
      if (is.null(prev) || identical(track_fp(prev, this_ym), track_fp(matched, this_ym))) {
        write_month_inputs(OUT_MGRID, this_ym, fp); next
      }
    }
  }
  cat(sprintf("\n[B] %s: %s\n", this_ym,
              if (!length(old) && !file.exists(out_f)) "new month" else "inputs changed, rebuilding"))
  
  m_start  <- as.POSIXct(paste0(this_ym, "-01 00:00:00"), tz = "UTC")
  m_end    <- seq(m_start, by = "1 month", length.out = 2)[2] - 30 * 60
  
  warm_t <- seq(m_start - WARMUP_H * 3600, m_start - 30 * 60,
                by = "30 min")
  has_warmup <- matched[.(warm_t), nomatch = 0L, .N] > 0
  
  timeline <- if(has_warmup){
    seq(m_start - WARMUP_H * 3600, m_end, by = "30 min")
    }else{
      seq(m_start, m_end, by = "30 min")
    }
    
  
  accum <- zero_mat()
  dmax <- lapply(N_RING, function(n) matrix(NA_integer_, nlat, nlon))
  
  # one circular buffer per window: ring holds the last N_RING frames,
  # roll is their running sum, maxes the running maximum of roll
  ring  <- lapply(N_RING, function(n) vector("list", n))
  roll  <- lapply(N_RING, function(n) zero_mat())
  maxes <- lapply(N_RING, function(n) zero_mat())
  pos   <- rep(1L, length(N_RING))
  
  for (j in seq_along(timeline)) {
    timetmp      <- timeline[j]
    in_mon <- timetmp >= m_start
    rate   <- read_frame(matched[.(timetmp), nomatch = 0L])   # mm/h, 0 where unattributed
    mm     <- rate * DT_H
    
    if (in_mon) {
      accum <- accum + mm
    }
    
    for (k in seq_along(N_RING)) {
      old <- ring[[k]][[pos[k]]]
      if (!is.null(old)) roll[[k]] <- roll[[k]] - old
      ring[[k]][[pos[k]]] <- mm
      roll[[k]] <- roll[[k]] + mm
      pos[k] <- pos[k] %% N_RING[k] + 1L
      
      if (in_mon) {
        dmax[[k]][roll[[k]] > maxes[[k]]] <- as.integer(format(timetmp, "%d"))
        maxes[[k]] <- pmax(maxes[[k]], roll[[k]])
      }
    }
    
    if (j %% 400 == 0) cat("  ", j, "/", length(timeline), "\n")
  }
  
  # --- sparsify and save ----------------------------------------------------
  idx <- which(accum > 0)
  if (!length(idx)) {
    cat("  no attributed rain, month skipped\n")
    if (file.exists(out_f)) unlink(out_f)
    write_month_inputs(OUT_MGRID, this_ym, fp)
    next
  }
  
  saveRDS(list(
    ym       = this_ym,
    idx      = idx,
    accum    = accum[idx],
    max      = setNames(lapply(maxes, function(m) m[idx]), as.character(RAIN_WINDOWS)),
    day_max = setNames(lapply(dmax, function(m) m[idx]), as.character(RAIN_WINDOWS)),
    n_frames = sum(timeline >= m_start)
  ), out_f)
  
  write_month_inputs(OUT_MGRID, this_ym, fp)
  cat(sprintf("  saved: %d wet cells (%.1f%% of grid)\n",
              length(idx), 100 * length(idx) / (nlat * nlon)))
}
if (file.exists(BT_DATA_PREV)) unlink(BT_DATA_PREV)   # compared, no longer needed

cat(sprintf("\nMonthly grids: %d on disk, %d months with TC activity\n",
            length(list.files(OUT_MGRID, pattern = "\\.rds$")), length(months)))
