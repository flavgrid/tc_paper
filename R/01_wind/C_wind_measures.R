# ============================================================================
# C_wind_measures.R
# ----------------------------------------------------------------------------
# Turns the per-storm wind output from B into a balanced REGION-month
# panel of intensity/extent measures.
#
# Reads:
#   BT_DATA      best-track table (A) - used for storm dates only
#   INDICES_RDS  sparse footprints and exposure per storm (B)
#   REGION       list with regional shapefile
#   POP_TMPL     gridded population rasters, one per epoch (POP weight only)
#
# Writes:
#   PANEL_CSV    balanced panel: region x year x month, one row per cell of
#                the calendar, zero where no storm occurred
#   STORM_CSV    storm-zone level measures, before aggregation (diagnostics)
# ============================================================================

CAT_SCALES <- list(
  PAGASA = list(
    breaks = c(17.5, 24.2, 32.5, 51, Inf),
    labels = c("TS", "STS", "TY", "STY")
  ),
  SS = list(
    breaks = c(32.9, 42.7, 49.4, 58.1, 70, Inf),
    labels = c("cat1", "cat2", "cat3", "cat4", "cat5")
  ),
  PAGSA_stl = list(
    breaks = c(17.5, 24.2, 32.5, 44, Inf),
    labels = c("TS", "STS", "TY", "STY")
  ), #smaller top limit
  SS_merged = list(
    breaks = c(32.9, 42.7, 49.4, Inf),
    labels = c("cat1", "cat2", "cat3_5")
  ) #merged SS
)

# ---------------------------------------------------------------------------
# GRID + TEMPLATE
# ---------------------------------------------------------------------------
grid     <- create_grid(GRID_SPEC)
template <- grid_template(GRID_SPEC)
GRID_DIM <- dim(grid$lat_grid)

zones <- make_zones(REGION$path, REGION$field, template, GRID_DIM)
# ---------------------------------------------------------------------------

# BREAKS CAT ----------------------------------------------------------------
# ---------------------------------------------------------------------------
sc_def <- resolve_scale(CAT_SCALE)
# ---------------------------------------------------------------------------
meta <- fread(BT_DATA)
indices <- readRDS(INDICES_RDS)
IMETA   <- attr(indices, "meta")

if (WIND_10MIN && startsWith(CAT_SCALE, "SS"))
  warning("SS thresholds are 1-min but winds are 10-min.")

if (!is.null(IMETA)) {
  if (!identical(as.integer(IMETA$dims), as.integer(GRID_DIM)))
    stop(sprintf("Grid mismatch: .RDS is %s, GRID_SPEC gives %s. Re-run B.",
                 paste(IMETA$dims, collapse = "x"), paste(GRID_DIM, collapse = "x")))
  if (!(.thr_key(THR) %in% IMETA$thr_key))
    stop(sprintf("THR = %s not in the .RDS threshold grid (%s). Add it to THR_GRID and re-run B.",
                 .thr_key(THR), paste(IMETA$thr_key, collapse = ", ")))
  if (!identical(IMETA$wind_10min, WIND_10MIN))
    stop("WIND_10MIN does not match the .RDS from B. Re-run B.")
} else {
  message("Legacy .RDS with no metadata: skipping grid/threshold validation.")
}

storm_info <- meta[id %in% names(indices)]
storm_info <- storm_info[, .(name       = name[1],
                       date_first = as.Date(datetime[1]),
                       date_last  = as.Date(datetime[.N]),
                       date_peak = as.Date(datetime[which.max(fifelse(dist_phl_km_hull < 100, vmax_ibt, NA_real_))]),
                       vmax_peak  = max(vmax_ibt, na.rm = TRUE)), by = id]
storm_info[is.na(date_peak), date_peak := date_last]
storm_info[, `:=`(year = year(date_peak), month = month(date_peak), day = day(date_peak))]
storm_info <- storm_info[year %in% FY:LY]
setorder(storm_info, year, month, day)
cat(sprintf("Storms to process: %d   (THR = %.1f m/s)\n",
            nrow(storm_info), THR))
# ---------------------------------------------------------------------------

# Construct the weight matrices and store them
wt <- list()
for(w in WEIGHT_LABELS){
  if(!is.null(TIME_VAR[[w]])){
    wt[[w]] <- list()
    for(yr in TIME_VAR[[w]]){
      w_mat <- weight_matrix(w, yr)
      yr_chr <- as.character(yr)
      wt[[w]][[yr_chr]] <- weights_table(normalize_weights(w_mat, zones), zones)
    }
  }else{
    w_mat <- weight_matrix(w, NULL)
    wt[[w]] <- weights_table(normalize_weights(w_mat, zones), zones)
  }
}
cell_zid <- wt$AREA[, .(cell, zid)]
setkey(cell_zid, cell)

meas_list <- list()
for(nid in seq_along(storm_info$id)){
  sid <- storm_info$id[nid]
  yr <- storm_info$year[nid]
  mn <- storm_info$month[nid]
  dy <- storm_info$day[nid]
  sc <- storm_cells(sid, THR, indices)

  # MEASURE
  u <- cell_zid[sc, on = "cell", nomatch = 0][
    , .(year = yr, month = mn, peak_day = dy,
        wind_max = max(fp),
        pdi_max  = max(pmax(0, (fp - THR)/THR)^3),
        edi_max  = max(edi)), by = zid]
  u[, cat := cut(wind_max, sc_def$breaks, labels = sc_def$labels, right = FALSE)]
  
  for (lab in WEIGHT_LABELS) {
    zt <- weights_for(lab, yr, TIME_VAR, wt)
    m <- zt[sc, on = "cell", nomatch = 0][
      , {
        hit <- fp >= THR
        wsum <- sum(w * hit)
        .(frac = wsum,
          exc  = if (wsum > 0) sum(w * (fp - THR) * hit) else 0)
      }, by = zid]
    setnames(m, c("frac", "exc"), paste0(c("frac_", "exc_"), lab))
    u <- merge(u, m, by = "zid", all.x = TRUE)
  }
  meas_list[[sid]] <- u
}

sz <- rbindlist(meas_list, idcol = "id")

# continuous measures: max within region-month
cont <- c("wind_max", "pdi_max", "edi_max",
          paste0("frac_", WEIGHT_LABELS), paste0("exc_", WEIGHT_LABELS))
agg_max <- sz[, lapply(.SD, max), by = .(zid, year, month), .SDcols = cont]

# category counts: sum
agg_cat <- sz[!is.na(cat), .(n = .N), by = .(zid, year, month, cat)]
agg_cat <- dcast(agg_cat, zid + year + month ~ cat,
                 value.var = "n", fill = 0)
setnames(agg_cat, sc_def$labels, paste0("n_", sc_def$labels), skip_absent = TRUE)

agg_nstr <- sz[, .(n_storms = uniqueN(id)), by = .(zid, year, month)]
agg_nhit <- sz[frac_AREA > 0, .(n_hit = uniqueN(id)), by = .(zid, year, month)]
agg_day <- sz[, .(peak_day = peak_day[which.max(wind_max)]), by = .(zid, year, month)]

panel_obs <- merge(agg_max,   agg_cat,  by = c("zid","year","month"), all = TRUE)
panel_obs <- merge(panel_obs, agg_nstr, by = c("zid","year","month"), all = TRUE)
panel_obs <- merge(panel_obs, agg_nhit, by = c("zid","year","month"), all.x = TRUE)
panel_obs <- merge(panel_obs, agg_day,  by = c("zid","year","month"), all.x = TRUE)

if(MULTI_UNION){
  # monitored Gen-AI assisted code:
  union_cells <- function(sids, thr, indices) {
    rbindlist(lapply(sids, storm_cells, thr, indices))[
      , .(fp = max(fp), edi = sum(edi)), by = cell]
  }
  
  multi <- sz[, .(sids = list(unique(id))), by = .(year, month)][
    lengths(sids) > 1]
  
  uni <- rbindlist(lapply(seq_len(nrow(multi)), function(g) {
    yr <- multi$year[g]; mn <- multi$month[g]
    uc <- union_cells(multi$sids[[g]], THR, indices)
    o  <- cell_zid[uc, on = "cell", nomatch = 0][
      , .(wind_max = max(fp),
          pdi_max  = max(pmax(0, (fp - THR)/THR)^3),
          edi_max  = max(edi)), by = zid]
    for (lab in WEIGHT_LABELS) {
      m <- weights_for(lab, yr, TIME_VAR, wt)[uc, on = "cell", nomatch = 0][
        , { hit <- fp >= THR; ws <- sum(w * hit)
        .(frac = ws, exc = if (ws > 0) sum(w * (fp - THR) * hit) else 0)}, by = zid]
      setnames(m, c("frac","exc"), paste0(c("frac_","exc_"), lab))
      o <- merge(o, m, by = "zid", all.x = TRUE)
    }
    o[, `:=`(year = yr, month = mn)]
  }))
  
  meas_cols <- cont
  panel_obs[uni, on = .(zid, year, month),
            (meas_cols) := mget(paste0("i.", meas_cols))]
}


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

num <- setdiff(names(panel), c("region", "zid", "year", "month", "peak_day"))
panel[, (num) := lapply(.SD, nafill, fill = 0), .SDcols = num]

# ======================================================================
# == LABELS ============================================================
# ======================================================================

#' One catalog block: a set of columns sharing a family.
#' joint = TRUE means the whole family enters one design together (cat dummies);
#' FALSE means one spec per name (frac across weights).
mk_family <- function(name, label, family, joint = FALSE, eligible = TRUE)
  data.table(name = name, label = label, family = family,
             joint = joint, eligible = eligible)

W_DESC <- c(AREA = "area", POP = "population", HUB = "hub-proximity")
stopifnot(all(WEIGHT_LABELS %in% names(W_DESC)))

# -- category dummies at region-month level ---------------------------------

wcat <- cut(panel$wind_max, sc_def$breaks, labels = sc_def$labels, right = FALSE)
for (lb in sc_def$labels)
  panel[, (paste0("cat_", lb)) := as.integer(n_storms > 0 & !is.na(wcat) & wcat == lb)]

# -- catalog ----------------------------------------------------------------
wind_catalog <- rbindlist(list(
  mk_family("wind_max", "Peak wind speed over the region-month (m/s, unweighted)", "wind_max"),
  mk_family("pdi_max",  "Power dissipation index at the peak cell (cubic hinge, normalised by THR)",
            "pdi_max", eligible = FALSE),
  mk_family("edi_max",  "Duration-integrated wind exposure at the peak cell",
            "edi_max", eligible = FALSE),
  mk_family(paste0("frac_", WEIGHT_LABELS),
            sprintf("Share of regional %s above %.1f m/s (extent)", W_DESC[WEIGHT_LABELS], THR),
            "frac"),
  mk_family(paste0("exc_", WEIGHT_LABELS),
            sprintf("%s-weighted wind excess above %.1f m/s (m/s, extent x intensity)",
                    tools::toTitleCase(W_DESC[WEIGHT_LABELS]), THR),
            "exc"),
  mk_family(paste0("n_", sc_def$labels),
            sprintf("Number of %s-class storms touching the region this month", sc_def$labels),
            "n"),
  mk_family(c("n_storms", "n_hit"),
            c("Number of storms whose footprint reached the region",
              sprintf("Number of storms reaching %.1f m/s in the region", THR)),
            "nstorm"),
  mk_family(paste0("cat_", sc_def$labels),
            sprintf("Worst storm of the region-month classed %s (dummy)", sc_def$labels),
            "cat", joint = TRUE)
))
fwrite(wind_catalog, CATALOG_CSV)

fwrite(panel, PANEL_CSV)
fwrite(sz,    STORM_CSV)
cat(sprintf("\nSaved:\n  %s  (%d rows)\n  %s  (%d rows)\n",
            PANEL_CSV, nrow(panel), STORM_CSV, nrow(sz)))




