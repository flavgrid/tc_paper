# working on the leads robustness checks

# ============================================================================
# build_estim_data(): expand shocks with lags, drop NA rows, build FE matrices
# ============================================================================

# -----------------------------------------------------------
# -------------------- DISCLAIMER ---------------------------
#
# This function only is useful for a Panel DL Framework
#
# -----------------------------------------------------------
# -----------------------------------------------------------

build_estim_data <- function(data, pl = 8, dep_v = DEPVAR, windm = WIND_MEASURE,
                             rainm = RAIN_MEASURE, ctrlm = NULL,
                             lag_ctrl = NULL,
                             omit_region = NULL, lags = NULL,
                             int_term = NULL, int_list = NULL,
                             time_fe = TRUE, std_int = NULL,
                             ctrl_catalog = NULL){
  
  if (is.null(lags)) lags <- 0:pl
  # Drop the matrix dimension on purpose
  df          <- data[["depvar"]][, dep_v]
  ids         <- data$ids_df
  
  keep <- if (is.null(omit_region)) rep(TRUE, nrow(ids)) else !(ids$region %in% omit_region)
  
  include_enso <- "enso" %in% ctrlm
  if (include_enso) {
    enso_nm  <- resolve_measure("enso", ctrl_catalog)
    live     <- enso_nm[colSums(data[["cshock"]][keep, enso_nm, drop = FALSE] != 0) > 0]
    enso_use <- if (time_fe) live[-length(live)] else live   # drop one only if time FE is on
    ctrlm    <- c(setdiff(ctrlm, c("enso", enso_nm)), enso_use)
  }
  ctrl_lagged <- setNames(ctrlm %in% names(lag_ctrl)[lag_ctrl], ctrlm)
  
  
  # -- 1. Create the lags for shocks based on input "pl" ---------------------  
  df   <- df[keep]
  ids  <- ids[keep, ]
  ids$region_id <- as.integer(factor(ids$region_id))
  wind_shocks <- lapply(windm, function(nm) add_lags(data[["wshock"]][keep, nm], lags, ids))
  rain_shocks <- lapply(rainm, function(nm) add_lags(data[["rshock"]][keep, nm], lags, ids))
  ctrl_blocks <- lapply(ctrlm, function(nm) {
    z <- data[["cshock"]][keep, nm]
    if (ctrl_lagged[[nm]]) add_lags(z, lags, ids) else matrix(z, nc = 1)
  })
  
  if(!is.null(int_term)){
    int_series <- lapply(int_term, function(inv) {
      invisible_merge(int_list[[inv]]$data, ids
                      , by_col = int_list[[inv]]$cols)
    })
    stopifnot(length(std_int) == length(int_term))
    for(s in seq_along(int_series)){
      if(std_int[s]){
        v <- as.numeric(unlist(int_series[[s]]))
        int_series[[s]] <- (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)   # drop the sd for centring only 
      }
    }
    intw_blocks <- list()
    for(i in seq_along(int_series)){
      intw_blocks[[i]] <- list()
      for(j in seq_along(wind_shocks)){
        intw_blocks[[i]][[j]] <- wind_shocks[[j]]*as.numeric(unlist(int_series[[i]]))
      }
    }
    intw_blocks <- do.call(c, intw_blocks)
    
    intr_blocks <- list()
    for(i in seq_along(int_series)){
      intr_blocks[[i]] <- list()
      for(j in seq_along(rain_shocks)){
        intr_blocks[[i]][[j]] <- rain_shocks[[j]]*as.numeric(unlist(int_series[[i]]))
      }
    }
    intr_blocks <- do.call(c, intr_blocks)
  }else{
    intw_blocks <- NULL
    intr_blocks <- NULL
  }
  
  # -- 2. Drop NA rows induced by lagging ------------------------------------  
  all_blocks <- c(wind_shocks, rain_shocks,
                  intw_blocks, intr_blocks,
                  ctrl_blocks)
  cb       <- do.call(cbind, all_blocks)
  pk       <- packr(cb)
  out_rows <- pk$na_rows
  
  w     <- vapply(all_blocks, ncol, integer(1))     # width per block
  start <- cumsum(c(1L, head(w, -1)))
  all_blocks <- lapply(seq_along(all_blocks), function(i)
    pk$mat[, start[i]:(start[i] + w[i] - 1L), drop = FALSE])
  
  
  nw <- length(windm); nr <- length(rainm) 
  if(!is.null(int_term)){
    ni    <- length(int_term)
    intwm <- paste0(rep(int_term, each = nw), "_x_", rep(windm, ni))
    intrm <- paste0(rep(int_term, each = nr), "_x_", rep(rainm, ni))
  }else{
    intwm <- NULL
    intrm <- NULL
  } 
  nwi <- length(intwm); nri <- length(intrm)
  
  wind_shocks <- setNames(all_blocks[seq_len(nw)],                            windm)
  rain_shocks <- setNames(all_blocks[nw + seq_len(nr)],                       rainm)
  intw_blocks <- setNames(all_blocks[nw + nr + seq_len(nwi)],                 intwm)
  intr_blocks <- setNames(all_blocks[nw + nr + nwi + seq_len(nri)],           intrm)
  ctrl_blocks <- setNames(all_blocks[nw + nr + nwi + nri + seq_along(ctrlm)], ctrlm)
  
  if (length(out_rows) > 0) {
    df  <- df[-out_rows]
    ids <- ids[-out_rows, ]
  }
  
  
  # -- 4. Build an integer id date vector ------------------------------------
  ids$date_idx <- as.integer(as.factor(ids$date_num))
  ids$region_id <- as.integer(factor(ids$region_id))
  
  # -- 5. Build FE dummy matrices (region-major ordering) ------------------
  n <- length(unique(ids$region_id))
  t <- length(unique(ids$date_num))
  
  indiv_fe <- matrix(0, nc = n, nr = nrow(ids))
  for (i in 1:n) indiv_fe[(t * (i - 1) + 1):(t * i), i] <- 1
  
  times_fe <- matrix(0, nc = t, nr = nrow(ids))
  for (i in 1:t) times_fe[seq(i, n * (t - 1) + i, t), i] <- 1
  
  ids$month <- as.numeric(substr(ids$date, 6, 7))
  region_month_fe <- matrix(0, nc = 12 * n, nr = nrow(ids))
  for (i in 1:n) {
    o_range <- which(ids$region_id == i)
    for (j in 1:12) {
      rng <- o_range[which(ids$month[o_range] == j)]
      region_month_fe[rng, (i - 1) * 12 + j] <- 1
    }
  }
  
  list(depvar = df, wshock = wind_shocks, rshock = rain_shocks,
       w_ints = intw_blocks, r_ints = intr_blocks,
       cshock = ctrl_blocks, ids_df = ids,
       reg_fe = indiv_fe, tim_fe = times_fe, rgm_fe = region_month_fe,
       n_obs = n, t_obs = t, pl = pl, lags = lags,
       DEPVAR = dep_v, WIND_MEASURE = windm, RAIN_MEASURE = rainm,
       CTRL_MEASURE = ctrlm, ctrl_lagged = ctrl_lagged)
}
