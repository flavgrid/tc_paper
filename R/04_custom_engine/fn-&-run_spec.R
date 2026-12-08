
# ----------------------------------------------------------------------------
# -- RUN SPEC ----------------------------------------------------------------
# ----------------------------------------------------------------------------
run_spec <- function(design,
                     SAVE_DIR        = NULL,
                     label           = NULL,
                     select_SEs      = c("iid", "clst_i", "clst_t", "dk", "clst_it"),
                     alpha           = 0.05,
                     overwrite       = FALSE) {
  
  t0_total <- Sys.time()
  
  if(is.null(label)) label <- paste0(DEPVAR,"_", WIND_MEASURE, "_", RAIN_MEASURE)
  if(design$toggles$region_month){
    label <- paste0(label, "_seas")
  }
  tag <- label
  
  if(!(overwrite)){
    if (!is.null(SAVE_DIR)) {
      out_file <- file.path(SAVE_DIR, paste0("results_", tag, ".rds"))
      if (file.exists(out_file)) {
        cat("  Skipping: results_", tag, ".rds already exists\n", sep = "")
        return(invisible(NULL))   # or: return(invisible(NULL))
      }
    }
  }
  
  y            <- design$y
  Xfull        <- design$Xfull
  Xs           <- design$Xw
  X_fe         <- design$Xz
  ids          <- design$ids
  k_sh         <- design$k_shock
  places       <- design$blocks
  shock_names  <- design$shock_names   
  lag_range    <- design$lag_range
  
  blocks <- names(places)
  wdt    <- lengths(places)                 # actual width per block
  hs     <- lapply(places, function(idx)
    if (length(idx) == 1L) 0L else lag_range)
  nice   <- function(b) paste0(toupper(substr(b, 1, 1)), substr(b, 2, nchar(b)))
  
  shocks_lab <- data.frame(
    places_in_X  = unlist(places, use.names = FALSE),
    block        = rep(blocks, times = wdt),
    shock_labels = unlist(mapply(function(b, h) paste0(nice(b), " L", h),
                                 blocks, hs, SIMPLIFY = FALSE), use.names = FALSE),
    h            = unlist(hs, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  
  # -- Extract the demeaned objects (FE) -------------------------------------- #
  y_fwl  <- fwl_resid(y,  X_fe)
  Xs_fwl <- fwl_resid(Xs, X_fe)
  
  # -- Extract the coeffs. and residuals. ------------------------------------- #
  fit       <- bols_fast(y_fwl, Xs_fwl)
  beta_obs  <- fit$beta
  e_hat     <- fit$mxy
  
  valid_SEs <- c("iid", "clst_i", "clst_t", "dk", "clst_it")
  
  if (is.null(select_SEs) || length(select_SEs) == 0) {
    stop(
      "You have to select at least one SE type in the following:\n",
      "  - 'iid'    : Classical (IID)\n",
      "  - 'clst_i' : Region-clustering\n",
      "  - 'clst_t' : Date-clustering\n",
      "  - 'dk'     : Driscoll-Kraay SEs\n",
      "  - 'clst_it': Two-way clustering"
    )
  }
  
  if (any(!select_SEs %in% valid_SEs)) {
    invalid <- setdiff(select_SEs, valid_SEs)
    stop(
      "Invalid SE type(s): ", paste(invalid, collapse = ", "), "\n",
      "You have to select from the following:\n",
      "  - 'iid'    : Classical (IID)\n",
      "  - 'clst_i' : Region-clustering\n",
      "  - 'clst_t' : Date-clustering\n",
      "  - 'dk'     : Driscoll-Kraay SEs\n",
      "  - 'clst_it': Two-way clustering"
    )
  }
  
  out <- compute_se(e_hat, Xs_fwl, ncol(Xfull), ids, 
                    type = select_SEs,
                    adj = TRUE,
                    slab = shocks_lab$shock_labels)
  
  names_col <- c("params", "coeff")
  results <-  as.data.frame(matrix(NA_real_, nc = length(names_col), nr = nrow(shocks_lab)))
  colnames(results) <- names_col
  results[, "params"]            <- shocks_lab$shock_labels
  results[, "coeff"]             <- beta_obs
  
  cumulat <-  as.data.frame(matrix(NA_real_, nc = length(names_col), nr = nrow(shocks_lab)))
  colnames(cumulat) <- names_col
  cumulat[, "params"] <- shocks_lab$shock_labels
  for (b in blocks) {
    idx <- places[[b]]
    cumulat[idx, "coeff"] <- cumsum(beta_obs[idx])
  }
  
  results$h     <- shocks_lab$h
  cumulat$h     <- shocks_lab$h
  results$block <- shocks_lab$block
  cumulat$block <- shocks_lab$block
  
  # ------------------------------------------------------------------------ #
  # Add CIs ---------------------------------------------------------------- #
  # ------------------------------------------------------------------------ #
  
  # -- Pointwise and Cumule CIs -------------------------------------------- #
  zc <- qnorm(1-alpha/2)
  
  Rcum <- matrix(0, nr = nrow(shocks_lab), nc = ncol(Xs))
  for (b in blocks) {
    idx <- places[[b]]
    for (p in seq_along(idx)) Rcum[idx[p], idx[1:p]] <- 1
  }
  
  ci_as_SEs_pw <-  lapply(out$V_and_SEs, function(x){
    se <- x[[2]]
    list(se = se,
         lo = results$coeff - zc * se,
         hi = results$coeff + zc * se,
         p  = 2 * pnorm(-abs(results$coeff / se)))
  })
  
  ci_as_SEs_cum <- lapply(out$V_and_SEs, function(x){
    cu <- sqrt(pmax(rowSums((Rcum %*% x[[1]]) * Rcum), 0))
    list(se = cu,
         lo = cumulat$coeff - zc * cu,
         hi = cumulat$coeff + zc * cu,
         p  = 2 * pnorm(-abs(cumulat$coeff / cu)))
  })
  
  list_results <- list(y = y,
                       y_fwl = y_fwl,
                       x_fwl = Xs_fwl,
                       fit = fit,
                       ids = ids,
                       beta = beta_obs,
                       e_hat = e_hat,
                       SEs = out,
                       places = places,
                       irfs_single = results,
                       irfs_cumule = cumulat,
                       ci_as_SEs_pw = ci_as_SEs_pw,
                       ci_as_SEs_cum = ci_as_SEs_cum,
                       alpha = alpha)
  
  if (!is.null(SAVE_DIR)) {
    if (!dir.exists(SAVE_DIR)) dir.create(SAVE_DIR, recursive = TRUE)
    saveRDS(list_results, file.path(SAVE_DIR, paste0("results_", tag, ".rds")))
    cat("  Saved: results_", tag, ".rds\n", sep = "")
  }
  invisible(list_results)
}

