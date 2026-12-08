# ============================================================================
# build_design(): function to run the estimation
# ============================================================================
#   lag_range   : vector to keep a specific lag-range, lag-window specs need  
#                 to be comparable, so estimated on an identical sample.
#   interaction : if TRUE, adds wind_l? * rain_l? product columns at each kept
#                 lag.

build_design <- function(est_data,
                         time_fe         = TRUE,
                         region_fe       = TRUE,
                         lag_range       = NULL,
                         substr_fe       = "time",
                         region_month    = FALSE) {
  
  ids <- est_data$ids_df
  pl  <- est_data$pl
  
  # -- Default lag-range set to 0:pl.
  if (is.null(lag_range)) lag_range <- est_data$lags
  lag_cols <- match(lag_range, est_data$lags)
  stopifnot(!anyNA(lag_cols))
  
  lag_suffix <- lag_range            # for naming
  
  # -- y matrix as the dependent variable ------------------------------------
  y <- matrix(est_data$depvar, nc = 1)
  
  add_block <- function(nm, M) {
    one <- ncol(M) == 1L
    lc  <- if (one) 1L else lag_cols
    ls  <- if (one) 0L else lag_suffix
    Xb <- M[, lc, drop = FALSE]                  # extract measures, # select only the lag_cols
    colnames(Xb) <- paste0(nm, "_l", ls)         # set colnames
    Xw_parts[[nm]]  <<- Xb                       # add it into the list        
    block_idx[[nm]] <<- cursor + seq_along(lc)   # idx for columns of rain
    cursor <<- cursor + length(lc)               # nbr of regressors  
  }
  
  # -- Organize the regressors 
  Xw_parts  <- list()
  block_idx <- list()
  cursor    <- 0
  
  
  for (nm in names(est_data$wshock)) add_block(paste0("w_" , nm), est_data$wshock[[nm]])
  for (nm in names(est_data$rshock)) add_block(paste0("r_" , nm), est_data$rshock[[nm]])
  for (nm in names(est_data$w_ints)) add_block(paste0("iw_", nm), est_data$w_ints[[nm]])
  for (nm in names(est_data$r_ints)) add_block(paste0("ir_", nm), est_data$r_ints[[nm]])
  for (nm in names(est_data$cshock)) add_block(paste0("c_" , nm), est_data$cshock[[nm]])
  
  Xw <- do.call(cbind, Xw_parts)
  
  Xw <- do.call(cbind, Xw_parts)
  
  reg_fe <- est_data$reg_fe; tim_fe <- est_data$tim_fe
  # drop one column only when both are present (they sum to the same constant)
  if (time_fe && region_fe) {
    if (substr_fe == "time") tim_fe <- tim_fe[, -ncol(tim_fe), drop = FALSE]
    if (substr_fe == "indi") reg_fe <- reg_fe[, -ncol(reg_fe), drop = FALSE]
  }
  Xz <- cbind(if (region_fe) reg_fe, if (time_fe) tim_fe)
  if (is.null(Xz)) Xz <- matrix(0, nrow(ids), 0)
  
  if (region_month) {
    rgm_fe <- est_data$rgm_fe
    del <- unique(c(if (time_fe)   1:12,
                    if (region_fe) seq(1, ncol(rgm_fe) - 11, 12)))
    if (length(del)) rgm_fe <- rgm_fe[, -del, drop = FALSE]
    Xz <- cbind(Xz, rgm_fe)
  }
  
  if (ncol(Xz) == 0) Xz <- matrix(1, nrow(ids), 1, dimnames = list(NULL, "const"))
  
  Xfull <- cbind(Xw, Xz)
  
  list(y           = y,
       Xfull       = Xfull,
       Xw          = Xw,
       Xz          = Xz,
       ids         = ids,
       k_shock     = ncol(Xw),
       k_fe        = ncol(Xz),
       shock_names = colnames(Xw),
       blocks      = block_idx,
       lag_range   = lag_range,
       toggles     = list(dep_var         = est_data$DEPVAR,
                          wind_measure    = est_data$WIND_MEASURE,
                          rain_measure    = est_data$RAIN_MEASURE,
                          ctrl_measure    = est_data$CTRL_MEASURE,
                          lag_range       = lag_range,
                          region_month    = region_month))
}
