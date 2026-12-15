# =============================================================================
# D - total_accum.R
# =============================================================================

# -----------------------------------------------------------------------------
# -- functions ----------------------------------------------------------------
# -----------------------------------------------------------------------------
zero_mat <- function() matrix(0, nlat, nlon)
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# Read one frame, masked to within RADIUS_KM of any active centre
# -----------------------------------------------------------------------------
read_frame_raw <- function(rows) {
  if (!nrow(rows)) return(zero_mat())
  
  nc <- nc_open(rows$file[1])
  p  <- ncvar_get(nc, "precipitation")
  nc_close(nc)
  p[p < 0] <- NA                                   # IMERG fill value
  p[is.na(p)] <- 0
  p
}

G <- readRDS(GRID_RDS)
nlat <- G$nlat; nlon = G$nlon

DT_H     <- 1/2                                    # 30 min from IMERG        

index_imerg <- function(dir) {
  f  <- list.files(dir, pattern = "^IMERG_\\d{8}_\\d{6}\\.nc4$", full.names = TRUE)
  ts <- as.POSIXct(sub("^IMERG_", "", tools::file_path_sans_ext(basename(f))),
                   format = "%Y%m%d_%H%M%S", tz = "UTC")
  idx <- data.table(datetime = ts, file = f)
  setkey(idx, datetime)
  idx
}

files <- index_imerg(IMERG_DIR)

# Create a balanced panel with expected measures
cal_obj <- cal_make(FY, LY, FP, LP, 1)$caldsm

# -----------------------------------------------------------------------------
# MAIN LOOP — one file per calendar month
# -----------------------------------------------------------------------------
months  <- cal_make(FY, LY, FP, LP, idp = 1)$caldsm
m_start <- as.POSIXct(sprintf("%04d-%02d-01 00:00:00", months[, 1], months[, 2]), tz = "UTC")
m_end   <- c(m_start[-1], seq(m_start[length(m_start)], by = "1 month", length.out = 2)[2]) - 30 * 60

# A month is recomputed when its grid is missing, was built from an incomplete
# set of files, or its IMERG files changed (Late -> Final, see DL_imerg.R).
tags    <- imerg_month_tags()
n_files <- files[, .N, by = .(ym = format(datetime, "%Y-%m"))]
stored  <- read_month_inputs(ALL_GRID)
month_fp <- function(m) paste(tags$imerg_tag[tags$ym == m][1] %||% "legacy",
                              n_files$N[n_files$ym == m][1] %||% 0L, sep = "/")
`%||%` <- function(a, b) if (length(a) == 0 || is.na(a)) b else a

n_miss <- 0L
for (nid in 1:nrow(months)) {
  ym <- sprintf("%04d%02d", months[nid, 1], months[nid, 2])
  ym_dash <- sprintf("%04d-%02d", months[nid, 1], months[nid, 2])
  out_f <- file.path(ALL_GRID, sprintf("precip_%s.rds", ym))
  fp  <- month_fp(ym_dash)
  old <- stored[ym == ym_dash, fingerprint]
  if (file.exists(out_f)) {
    if (length(old) && identical(old, fp)) next
    if (!length(old)) {                                   # built before fingerprints
      g <- readRDS(out_f)
      if (g$n_read == g$n_expected && !nrow(tags[tags$ym == ym_dash])) {
        write_month_inputs(ALL_GRID, ym_dash, fp); next
      }
    }
    cat(sprintf("[D] %s: inputs changed or incomplete, rebuilding\n", ym_dash))
  }
  n_read <- 0L
  
  nid_start  <- m_start[nid]
  nid_end    <- m_end[nid]
  timeline <- seq(nid_start, nid_end, by = "30 min")
  
  accum <- zero_mat()
  
  for (j in seq_along(timeline)) {
    timetmp      <- timeline[j]
    rows <- files[.(timetmp), nomatch = 0L]
    if (nrow(rows)) n_read <- n_read + 1L else n_miss <- n_miss + 1L
    rate <- read_frame_raw(rows)
    mm     <- rate * DT_H
    accum <- accum + mm
    
    if (j %% 400 == 0) cat("  ", j, "/", length(timeline), "\n")
  }
  
  # --- save ----------------------------------------------------
  saveRDS(list(
    ym = ym,
    accum    = accum,
    n_read   = n_read,
    n_expected = length(timeline)
  ), out_f)
  write_month_inputs(ALL_GRID, ym_dash, fp)
  cat(sprintf("%s done — %d/%d frames, %.0f mm mean accum\n",
              ym, n_read, length(timeline), mean(accum)))
}
cat("Missing granules:", n_miss, "\n")


# ---------------------------------------------------------------------------
# 1. GRID + TEMPLATE (from the grid B)
# ---------------------------------------------------------------------------
G <- readRDS(GRID_RDS)
half     <- G$res / 2
template <- rast(nrows = G$nlat, ncols = G$nlon,
                 ext = ext(min(G$lon) - half, max(G$lon) + half,
                           min(G$lat) - half, max(G$lat) + half),
                 crs = "EPSG:4326")
GRID_DIM <- c(G$nlat, G$nlon)

# FLOOD filter defined outside
if(FLOOD_IN){
  fl <- flip_mat(resample(rast(file.path(FLOOD_DIR, sprintf("flood_ext_%s_01deg.tif", RETURN_PERIOD))),
                          template, method = "bilinear"))
  fl_raw <- rast(file.path(FLOOD_DIR, sprintf("flood_raw_%s.tif", RETURN_PERIOD)))
}


# Make zones
zones <- make_zones(REGION$path, REGION$field, template, GRID_DIM)

lat_grid <- matrix(G$lat, nrow = G$nlat, ncol = G$nlon, byrow = FALSE)
lon_grid <- matrix(G$lon, nrow = G$nlat, ncol = G$nlon, byrow = TRUE)


# WEIGHT MATRIX
# Construct the weight matrices and store them
wt <- list()
for (w in WEIGHT_LABELS) {
  if (!is.null(TIME_VAR[[w]])) {
    for (yr in TIME_VAR[[w]]) {
      wl     <- weight_matrix(w, yr, G$res, lat_grid, lon_grid, fl_raw)
      yr_chr <- as.character(yr)
      for (nm in names(wl))
        wt[[nm]][[yr_chr]] <- weights_table(normalize_weights(wl[[nm]], zones), zones)
    }
  } else {
    wl <- weight_matrix(w, yr = NULL, G$res, lat_grid, lon_grid, fl_raw)
    for (nm in names(wl))
      wt[[nm]] <- weights_table(normalize_weights(wl[[nm]], zones), zones)
  }
}

frames <- list.files(ALL_GRID, pattern = "\\.rds$")
list_frames  <- file.path(ALL_GRID, frames)

meas_list <- list()
for(ym in seq_along(list_frames)){
  tmp_ym <- readRDS(list_frames[ym])
  if (tmp_ym$n_read != tmp_ym$n_expected)
    stop(sprintf("%s incomplete: %d/%d frames read", tmp_ym$ym,
                 tmp_ym$n_read, tmp_ym$n_expected))
  ac <- data.table(cell = seq_len(prod(GRID_DIM)), accum_all = as.vector((tmp_ym$accum)))
  ac <- ac[accum_all > 0]
  
  yr <- as.integer(substr(tmp_ym$ym, 1, 4))
  mn <- as.integer(substr(tmp_ym$ym, 5, 6))
  
  if (!(yr %in% FY:LY)) next
  
  v <- NULL
  for (lab in names(wt)) {
    zt <- weights_for(lab, yr, TIME_VAR, wt)
    m  <- zt[ac, on = "cell", nomatch = 0][, .(x = sum(w * accum_all)), by = zid]
    setnames(m, "x", paste0("accum_tot_", lab))
    v <- if (is.null(v)) m else merge(v, m, by = "zid", all = TRUE)
  }
  v[, `:=`(year = yr, month = mn)]
  name_char <- as.character(tmp_ym$ym)
  meas_list[[name_char]] <- v
}

panel_obs <- rbindlist(meas_list)

# Create a balanced panel with expected measures
cal_obj <- cal_make(FY, LY, FP, LP, 1)$caldsm
reg_nam <- zones$lookup$region

reg_vec <- rep(reg_nam, each = nrow(cal_obj))
dat_vec <- do.call(rbind, rep(list(cal_obj), length(reg_nam)))

panel <- data.table(region = reg_vec,
                    year   = dat_vec[, 1],
                    month  = dat_vec[, 2])
panel <- merge(panel, zones$lookup, by = "region", all.x = TRUE)
panel <- merge(panel, panel_obs, by = c("zid", "year", "month"), all.x = TRUE)


stopifnot(!anyNA(panel))

pr <- fread(PANEL_CSV)[, c("zid", "year", "month",
                           paste0("accum_", names(wt))), with = FALSE]
panel <- merge(panel, pr, by = c("zid", "year", "month"), all.x = TRUE)

if (anyNA(panel)) stop("panel_rain and the total-rain panel disagree on zid/year/month")

for (lab in names(wt))
  panel[, (paste0("accum_ntc_", lab)) :=
          get(paste0("accum_tot_", lab)) - get(paste0("accum_", lab))]

stopifnot(panel[, all(.SD >= -1e-6), .SDcols = patterns("^accum_ntc_")])
panel[, (paste0("accum_", names(wt))) := NULL]   # drop the TC columns, they live in panel_rain

panel[, date := as.Date(paste0(year, "-", month, "-01"))]

if(file.exists(PANEL_CONTROL_RDS)){
  pnl_ctrl <- readRDS(PANEL_CONTROL_RDS)
  pnl_ctrl[["total_rain"]] <- panel
  saveRDS(pnl_ctrl, PANEL_CONTROL_RDS)
}else{
  pnl_ctrl <- list(total_rain = panel)
  saveRDS(pnl_ctrl, PANEL_CONTROL_RDS)
}

cat(sprintf("\nSaved:\n  %s  (%d rows)\n",
            PANEL_CONTROL_RDS, nrow(panel)))

ctrl_catalog <- rbindlist(list(
  mk_family(paste0("accum_tot_", names(wt)),
            sprintf("%s-weighted total rainfall over the month (mm, all sources)",
                    tools::toTitleCase(W_DESC[names(wt)])), "accum_tot"),
  mk_family(paste0("accum_ntc_", names(wt)),
            sprintf("%s-weighted non-TC rainfall (total minus TC-attributed, mm)",
                    tools::toTitleCase(W_DESC[names(wt)])), "accum_ntc")
))


#now the catalog
if(file.exists(CATALOG_CONTROL_CSV)){
  catalog <- fread(CATALOG_CONTROL_CSV)
  catalog <- rbind(catalog, ctrl_catalog)
  catalog <- unique(catalog)
  fwrite(catalog, CATALOG_CONTROL_CSV)
}else{
  fwrite(ctrl_catalog, CATALOG_CONTROL_CSV)
}

