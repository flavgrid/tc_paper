# C_rain_measures.R

# Construct the measures in a panel

# 72h max is better than accum for weighted average
# what's the threshold? 180 over 72h? can be a point of departure

# also same for 24h,  not 6h
# Define THR_WINDOW_H as a vector

stopifnot(THR_WINDOW_H %in% PANEL_WINDOWS)
stopifnot(all(PANEL_WINDOWS %in% RAIN_WINDOWS))

CAT_SCALES <- list(
  PAGASA = list(
    breaks = c(-Inf, 60, 180, Inf),
    labels = c("light", "moderate", "heavy")
  ),
  # PAGASA Heavy Rainfall Outlook, 24-h totals: 50-100 moderate to heavy,
  # 100-200 heavy to intense, >= 200 intense to torrential.
  OUTLOOK = list(
    breaks = c(50, 100, 200, Inf),
    labels = c("moderate_heavy", "heavy_intense", "intense_torrential")
  ),
  cat4 = list(
    breaks = c(50, 100, 200, 300, Inf),
    labels = c("moderate", "heavy", "intense", "torrential")
  )
)

# BREAKS CAT ----------------------------------------------------------------
# ---------------------------------------------------------------------------
sc_def <- resolve_scale(CAT_SCALE)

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


THR_KEY  <- as.character(THR_WINDOW_H)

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
cell_zid <- wt$AREA[, .(cell, zid)]
setkey(cell_zid, cell)

frames <- list.files(OUT_MGRID, pattern = "\\.rds$")
out_f  <- file.path(OUT_MGRID, frames)


THR_COL <- sprintf("max%02d", THR_WINDOW_H)
mx_cols  <- sprintf("max%02d", PANEL_WINDOWS)
day_cols <- sprintf("day%02d", PANEL_WINDOWS)

meas_list <- list()
for(ym in seq_along(out_f)){
  tmp_ym <- readRDS(out_f[ym])
  sc     <- rain_cells(tmp_ym)
  
  yr <- as.integer(substr(tmp_ym$ym, 1, 4))
  mn <- as.integer(substr(tmp_ym$ym, 6, 7))

  if (!(yr %in% FY:LY)) next
  
  u <- cell_zid[sc, on = "cell", nomatch = 0][
    , {
      r <- list()
      for (i in seq_along(PANEL_WINDOWS)) {
        k <- which.max(.SD[[mx_cols[i]]])
        r[[sprintf("rmax%02d", PANEL_WINDOWS[i])]] <- .SD[[mx_cols[i]]][k]
        if (PANEL_DAYS)
          r[[sprintf("day%02d",  PANEL_WINDOWS[i])]] <- .SD[[day_cols[i]]][k]
      }
      r
    }, by = zid, .SDcols = c(mx_cols, day_cols)]
  
  u[, `:=`(year = yr, month = mn)]
  u[, cat := cut(get(sprintf("rmax%02d", THR_WINDOW_H)),
                 sc_def$breaks, labels = sc_def$labels, right = FALSE)]
  
  # weighted, one block per weight
  for (lab in names(wt)) {
    zt <- weights_for(lab, yr, TIME_VAR, wt)
    m <- zt[sc, on = "cell", nomatch = 0][
      , {
        x   <- get(THR_COL)
        hit <- x >= THR_MM
        .(int   = sum(w * x),
          frac  = sum(w * hit),
          exc   = sum(w * (x - THR_MM) * hit),
          accum = sum(w * accum))
      }, by = zid]
    setnames(m, c("int", "frac", "exc", "accum"),
             paste0(c("int_", "frac_", "exc_", "accum_"), lab))
    u <- merge(u, m, by = "zid", all.x = TRUE)
  }
  
  meas_list[[tmp_ym$ym]] <- u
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

num <- setdiff(names(panel),
               c("region", "zid", "year", "month", "cat",
                 grep("^day", names(panel), value = TRUE)))
panel[, (num) := lapply(.SD, nafill, fill = 0), .SDcols = num]

for (lb in sc_def$labels)
  panel[, (paste0("cat_", lb)) := as.integer(!is.na(cat) & cat == lb)]

fwrite(panel, PANEL_CSV)
cat(sprintf("\nSaved:\n  %s  (%d rows)\n",
            PANEL_CSV, nrow(panel)))

W_DESC <- c(AREA = "area", POP = "population", HUB = "hub-proximity",
            AREA_fl = "flood-weighted area", POP_fl = "flood-weighted population",
            HUB_fl  = "flood-weighted hub-proximity")

W_ALL <- names(wt)   # the six labels after the FLOOD_IN expansion

rain_catalog <- rbindlist(list(
  mk_family(sprintf("rmax%02d", PANEL_WINDOWS),
            sprintf("Peak %dh rainfall over the region-month (mm, unweighted)", PANEL_WINDOWS),
            "rmax"),
  mk_family(paste0("int_", W_ALL),
            sprintf("%s-weighted mean of the %dh maximum (mm, unconditional level)",
                    tools::toTitleCase(W_DESC[W_ALL]), THR_WINDOW_H),
            "int"),
  mk_family(paste0("frac_", W_ALL),
            sprintf("Share of regional %s with %dh rainfall above %d mm (extent)",
                    W_DESC[W_ALL], THR_WINDOW_H, THR_MM),
            "frac"),
  mk_family(paste0("exc_", W_ALL),
            sprintf("%s-weighted rainfall excess above %d mm (mm, extent x intensity)",
                    tools::toTitleCase(W_DESC[W_ALL]), THR_MM),
            "exc"),
  mk_family(paste0("accum_", W_ALL),
            sprintf("%s-weighted TC rainfall accumulated over the month (mm, no threshold)",
                    tools::toTitleCase(W_DESC[W_ALL])),
            "accum"),
  mk_family(paste0("cat_", sc_def$labels),
            sprintf("Region-month %dh maximum classed %s (dummy)", THR_WINDOW_H, sc_def$labels),
            "cat", joint = TRUE)
))
fwrite(rain_catalog, CATALOG_CSV)