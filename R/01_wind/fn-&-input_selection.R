library(data.table)

OMEGA     <- 7.2921e-5
KT_TO_MS  <- 0.5144444
KM_PER_NM <- 1.852

# ==============================================================
# predict_Rmax_from_R34kt()
# CK22 formula: estimate Rmax from Vmax, R34 (azimuthal-mean km), and lat.
# Returns NA if any input is missing.
# ==============================================================
predict_Rmax_from_R34kt <- function(VmaxNHC_ms, R34ktmean_km, lat, bias_adjust = FALSE) {
  if (is.na(VmaxNHC_ms) || is.na(R34ktmean_km) || is.na(lat)) return(NA_real_)
  
  R34m <- R34ktmean_km * 1000
  fcor <- 2 * OMEGA * sin(abs(lat) * pi / 180)
  V34  <- 34 * KT_TO_MS
  M34  <- R34m * V34 + 0.5 * abs(fcor) * R34m^2
  half <- 0.5 * fcor * R34m
  MmaxM34 <- 0.699 * exp(-0.00618 * (VmaxNHC_ms - V34) +
                           -0.00210 * (VmaxNHC_ms - V34) * half)
  Rmax <- (VmaxNHC_ms / fcor) *
    (sqrt(1 + 2 * fcor * (MmaxM34 * M34) / VmaxNHC_ms^2) - 1)
  Rmax_km <- Rmax / 1000
  
  if (bias_adjust && is.finite(Rmax_km) && Rmax_km > 60) {
    Rmax_km <- (1 / 0.76) * (Rmax_km - 9.02)
  }
  Rmax_km
}

# ==============================================================
# resolve_storm()
# Resolves R34 / Rmax for ONE storm (rows already ordered by datetime).
# ==============================================================
resolve_storm <- function(st, tau, rmax_tau, relevant_dist_km, prefer_ck22,
                          bias_adjust, r34_xu_col, rmax_xu_col) {
  n <- nrow(st)
  
  # ---- step 1a: motion-corrected wind speed, above-threshold flag ----
  Vms <- st$vmax_ibt * KT_TO_MS
  Vmm <- Vms - 0.55 * st$trans_sp_ibt * KT_TO_MS
  above <- !is.na(Vmm) & Vmm >= 17.49
  
  # ---- step 1b: candidate series, common units (azimuthal-mean km) ----
  ibt_R34  <- st$r34_ibt * 0.85 * KM_PER_NM
  ibt_Rmax <- st$rmw_ibt * KM_PER_NM
  xu_R34   <- st[[r34_xu_col]]
  xu_Rmax  <- st[[rmax_xu_col]]
  
  # ---- step 2: the "relevant" window used for every coverage check below ----
  # above threshold AND close to the Philippines; falls back to just "above"
  # if the storm was never within relevant_dist_km while above threshold
  rel <- above & (st$dist_phl_km_hull < relevant_dist_km)
  if (sum(rel, na.rm = TRUE) == 0) rel <- above
  n_rel <- sum(rel, na.rm = TRUE)
  
  # if the storm never reaches threshold intensity anywhere, there is no
  # source to choose and nothing will be usable - return NAs directly
  # instead of computing a meaningless source label
  if (n_rel == 0) {
    return(data.table(
      .row        = st$.row,
      R34_use_km  = NA_real_,
      Rmax_use_km = NA_real_,
      src         = NA_character_,
      rmax_src    = NA_character_,
      ibt_r34_cov = NA_real_,
      rmax_cov    = NA_real_
    ))
  }
  
  # ---- step 4: choose ONE source for the whole storm, based on R34 coverage ----
  # (n_rel > 0 here - guaranteed by the early return above)
  ibt_r34_cov <- sum(!is.na(ibt_R34) & rel, na.rm = TRUE) / n_rel
  
  if (ibt_r34_cov >= tau) {
    source_used <- "ibt"
    R34  <- ibt_R34
    RMAX <- ibt_Rmax
  } else {
    source_used <- "xu"
    R34  <- xu_R34
    RMAX <- xu_Rmax
  }
  
  # ---- step 5: is the chosen source's Rmax complete enough to trust? ----
  rmax_cov <- sum(!is.na(RMAX) & rel, na.rm = TRUE) / n_rel
  use_ck22 <- prefer_ck22 || (rmax_cov < rmax_tau)
  
  if (use_ck22) {
    for (i in 1:n) {
      if (!is.na(R34[i]) && !is.na(Vms[i]) && !is.na(st$lat[i])) {
        RMAX[i] <- predict_Rmax_from_R34kt(Vms[i], R34[i], st$lat[i], bias_adjust)
      } else {
        RMAX[i] <- NA_real_
      }
    }
    rmax_source <- "ck22"
  } else {
    rmax_source <- source_used
    # RMAX keeps whatever gaps it already had - no row-level filling,
    # so we never mix observed and CK22 values within one storm
  }
  
  # ---- step 6: final usability check ----
  usable <- above & !is.na(R34) & !is.na(RMAX)
  
  data.table(
    .row        = st$.row,
    R34_use_km  = ifelse(usable, R34,  NA_real_),
    Rmax_use_km = ifelse(usable, RMAX, NA_real_),
    src         = ifelse(usable, source_used, NA_character_),
    rmax_src    = ifelse(usable, rmax_source, NA_character_),
    ibt_r34_cov = round(ibt_r34_cov, 3),
    rmax_cov    = round(rmax_cov, 3)
  )
}

# ==============================================================
# build_model_inputs()
# Runs resolve_storm() once per storm and merges the results back
# onto the full data.table.
# ==============================================================
build_model_inputs <- function(dt, tau = 0.5, rmax_tau = 0.7,
                               relevant_dist_km = 350, prefer_ck22 = FALSE,
                               bias_adjust = FALSE, use_smoothed_xu = TRUE) {
  dt <- copy(dt)
  setorder(dt, id, datetime)
  dt[, .row := .I]
  
  r34_xu_col  <- if (use_smoothed_xu) "r34_sm_xu"  else "r34_xu"
  rmax_xu_col <- if (use_smoothed_xu) "rmax_sm_xu" else "rmax_xu"
  
  needed_cols <- c(".row", "vmax_ibt", "trans_sp_ibt", "lat",
                   "r34_ibt", "rmw_ibt", "dist_phl_km_hull",
                   r34_xu_col, rmax_xu_col)
  
  resolved <- dt[, resolve_storm(.SD, tau, rmax_tau, relevant_dist_km,
                                 prefer_ck22, bias_adjust, r34_xu_col, rmax_xu_col),
                 by = id, .SDcols = needed_cols]
  resolved[, id := NULL]
  
  dt <- merge(dt, resolved, by = ".row", all.x = TRUE)
  setorder(dt, id, datetime)
  dt[, .row := NULL]
  dt[]
}

# ==============================================================
# tau = 0 gives you an IBTrACS-only run for free:
# ibt_r34_cov >= 0 is always TRUE, so source_used is always "ibt",
# and storms with no IBTrACS R34 anywhere just end up with NA
# (usable = FALSE) instead of falling back to Xu.
#   BT_DATA_ibt_only <- build_model_inputs(dt, tau = 0)
# ==============================================================