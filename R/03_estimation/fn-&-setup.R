# ============================================================================
# load fn-&-to_panel.R
# ============================================================================


cal_make <- function(nfy, nly, nfp, nlp, idp){
  
  # Sample Period #
  #nfy     # First Year of Data Set #
  #nfq        # First period of Data Set #
  #nfm        # First month in data set #
  #nly    # Last Year of Data Set #
  #nlq       # Last period of Data Set #
  #nlm       # Last Month in Data Set #
  #idp <- month = 1 quarter = 2
  
  
  if(idp == 1){
    nper =12
    dnobs_m <- nper*(nly-nfy-1)+nlp+(nper+1-nfp)
    calvec_m <- seq(nfy+(nfp-1)/nper, nly+(nlp-1)/nper, 1/nper)
    caldsm <- matrix(0, dnobs_m, 2)
    yr = nfy
    mt = nfp-1
    for(i in 1:dnobs_m){
      mt = mt+1
      if(mt>12){
        mt = 1
        yr = yr+1
      }
      caldsm[i,1]= yr
      caldsm[i,2] = mt
    }
    return(list(caldsm = caldsm, dnobs_m = dnobs_m, calvec_m = calvec_m))
  }
  
  if(idp == 2){
    nper = 4
    dnobs_q <- nper*(nly-nfy-1)+nlp+(nper+1-nfp)
    calvec_q <- seq(nfy+(nfp-1)/nper, nly+(nlp-1)/nper, 1/nper)
    
    caldsq <- matrix(0, dnobs_q, 2)
    yr = nfy
    qt = nfp-1
    for(i in 1:dnobs_q){
      qt = qt+1
      if(qt>4){
        qt = 1
        yr = yr+1
      }
      caldsq[i,1]= yr
      caldsq[i,2] = qt
    }
    return(list(caldsq = caldsq, dnobs_q = dnobs_q, calvec_q = calvec_q))
  }
}
packr <- function(x){
  if(class(x)[1] == "matrix"){
    y <- x[complete.cases(x), , drop = FALSE]
  }else{
    y <- x[complete.cases(x)]
  }
  na_rows <- which(!complete.cases(x))
  return(list(mat = y, na_rows = na_rows))
}
lagmatrix <- function(x, p_lags){
  lp   <- length(p_lags)
  nc   <- ncol(x)
  lmat <- matrix(NA, nrow(x), nc * lp)
  for (i in 1:nc){
    for (k in seq_len(lp)){
      lmat[, i + nc * (k - 1)] <- lag(x[, i], p_lags[k])
    }
  }
  return(lmat)
}
bols_reg_packr <- function(y,x){
  tmp <- packr(cbind(y,x))$mat
  y <- tmp[,1]
  x <- matrix(tmp[,2:ncol(tmp)], nr = length(y))
  bols <- solve(t(x)%*%x)%*%t(x)%*%y
  pxy <- x%*%bols
  mxy <- y - x%*%bols
  ssr <- sum(mxy^2)
  ym <- y - rep(mean(y), length(y))
  tss <- sum(ym^2)
  r2 <- (tss-ssr)/(tss)
  ar2 <- 1 - (1-r2)*(nrow(x)/(nrow(x)-ncol(x)))
  px <- x%*%solve(t(x)%*%x)%*%t(x)
  return(list(bols = bols, pxy = pxy, mxy = mxy, ssr = ssr, tss= tss, ym = ym, r2 = r2, ar2= ar2, px = px))
}
lag <- function(x, p){
  nr <- length(x)
  xlag <- matrix(NA, length(x), 1)
  if(p >= 0){
    xlag[(p+1):nr] = x[1:(nr-p)]
  }else{
    xlag[1:(nr+p)] = x[(1-p):nr]
  }
  return(xlag)
}
fct_panel_trs <- function(x, y, fct){
  # Function to apply a function on each group of a panel
  
  # y is the grouping column
  # unit is the name of the unit column
  # X is a matrix or a data frame to transform
  # fct is the function to apply column-wise
  
  # 1 step, separate the matrix X in a list of "n" elements
  list_x <- split(x, f = y)
  ymat <- lapply(list_x, function(y){
    apply(y, 2, fct)
  })
  yotp <- do.call(rbind, ymat)
  return(yotp)
}
ld_transfo <- function(z){
  return(log(z) - log(lag(z,1)))
}
ldp_transfo <- function(z){
  return(log(z) - log(lag(z,12)))
}
gr_transfo <- function(z){
  return((z - lag(z,12))/lag(z,12))
}


#' A measure name resolves to itself; a family name to all its columns.
resolve_measure <- function(x, cat) {
  if (is.null(x)) return(character(0))
  unlist(lapply(x, function(nm) {
    if (nm %in% cat$name)   return(nm)
    if (nm %in% cat$family) return(cat$name[cat$family == nm])
    stop("'", nm, "' is neither a measure nor a family. Families: ",
         paste(unique(cat$family), collapse = ", "))
  }), use.names = FALSE)
}
select_measures <- function(panel, cat, side) {
  miss <- setdiff(cat$name, names(panel))
  if (length(miss))
    stop(side, " panel is missing: ", paste(miss, collapse = ", "),
         "\n  Panel and catalog disagree - re-run stage C for that pipeline.")
  panel[, cat$name]
}


#' z    : single column (the function splits by region, so it needs a vector)
#' lags : integer vector, negative = lead, 0 = contemporaneous.
#'        Columns come out in the order given.
add_lags <- function(z, lags, ids) {
  tmp <- split(z, f = ids$region_id)
  otp <- lapply(tmp, function(a)
    lagmatrix(x = matrix(a, nc = 1), p_lags = lags))
  do.call(rbind, otp)
}


# ============================================================================
# helpers/se_sandwiches.R
# ============================================================================
# Manual implementation of the four robust SE estimators on a panel:
#   classical, cluster-by-region, cluster-by-date, Driscoll-Kraay, two-way.
#
# Every estimator goes through the same template:
#   H            <- X_tld * e_hat                     # score matrix
#   H_g          <- rowsum(H, group = cluster_idx)    # within-cluster sums
#   S_<grouping> <- crossprod(H_g)                    # meat
#   V            <- wtw_inv %*% S %*% wtw_inv         # sandwich
# Driscoll-Kraay adds Newey-West HAC on top of date-aggregated scores.
# ============================================================================

# ----------------------------------------------------------------------------
# bols_fast / bols_full / bols_reg
# ----------------------------------------------------------------------------*

# bols_fast recovers betas, fast and efficient.
bols_fast <- function(y, X) {
  beta  <- solve(crossprod(X), crossprod(X, y))
  resid <- y - X %*% beta
  list(beta = as.numeric(beta), mxy = as.numeric(resid))
}

# bols_full adds the diagnostics we want once (pxy, ssr, r2). 
bols_full <- function(y, X) {
  beta  <- solve(crossprod(X), crossprod(X, y))
  pxy   <- X %*% beta
  mxy   <- y - pxy
  ssr   <- sum(mxy^2)
  ym    <- y - mean(y)
  tss   <- sum(ym^2)
  r2    <- 1 - ssr/tss
  ar2   <- 1 - (1 - r2) * (nrow(X) / (nrow(X) - ncol(X)))
  list(beta = as.numeric(beta), bols = beta,
       pxy = as.numeric(pxy),   mxy  = as.numeric(mxy),
       ssr = ssr, tss = tss, r2 = r2, ar2 = ar2)
}

# bols_reg materializes the projection matrix 
bols_reg <- function(y,x){
  bols <- solve(t(x)%*%x)%*%t(x)%*%y
  pxy <- x%*%bols
  mxy <- y - x%*%bols
  ssr <- sum(mxy^2)
  ym <- y - rep(mean(y), length(y))
  tss <- sum(ym^2)
  r2 <- (tss-ssr)/(tss)
  ar2 <- 1 - (1-r2)*(nrow(x)/(nrow(x)-ncol(x)))
  px <- x%*%solve(t(x)%*%x)%*%t(x)
  mx <- diag(nrow(x)) - x%*%solve(t(x)%*%x)%*%t(x)
  return(list(bols = bols, pxy = pxy, mxy = mxy, ssr = ssr, tss= tss, ym = ym, r2 = r2, ar2= ar2, px = px, mx = mx))
}

# ----------------------------------------------------------------------------
# fwl_resid(): y - Z (Z'Z)^-1 Z' y  without building heavy projections matrices
# ----------------------------------------------------------------------------
fwl_resid <- function(y, Z) {
  beta <- solve(crossprod(Z), crossprod(Z, y))
  y - Z %*% beta
}


# ----------------------------------------------------------------------------
# compute_se -----------------------------------------------------------------
# -- Asymptotic SEs ----------------------------------------------------------
# - Calculate clustered by region, clustered by date, DK and two-way --------- 
# ----------------------------------------------------------------------------

#ONLY WORK BECAUSE THE PANEL IS BALANCED
compute_se <- function(e_hat = e_hat, X = Xs_fwl, k = ncol(Xfull), ids = ids, 
                       type = c("iid", "clst_i", "clst_t", "dk", "clst_it"),
                       adj = TRUE,
                       slab = slab){
  
  nN  <- length(unique(ids$region))
  nT  <- length(unique(ids$date))
  nNT <- nrow(ids)
  
  xtx_inv <- solve(crossprod(X))
  
  # -- H matrix, the base of all clusters ------------------------------------ #
  H <- e_hat * X # equivalent of diag(e_hat) %*% X but faster
  
  out <- list()
  
  if("iid" %in% type){
    # -- 0. Classical IID SEs ------------------------------------------------- #
    sigma2_hat <- crossprod(e_hat) / (nNT - k)
    V_classic  <- as.numeric(sigma2_hat) * xtx_inv
    
    out[["iid"]] <- list(
      v_classic  = V_classic,
      se_classic = sqrt(diag(V_classic))
    )
  }
  
  if("clst_i" %in% type){
    # -- 1. Region clustered SEs --------------------------------------------- #
    G_s <- matrix(0, nc = nN, nr = nNT)
    
    for(i in 1:nN){
      G_s[(nT * (i - 1) + 1):(nT * i), i] <- 1
    }
    
    H_g_mat  <- t(G_s) %*% H
    S_region <- crossprod(H_g_mat)
    
    k_cluster_g <- k - nN + 1
    c_region <- (nN / (nN - 1)) *
      ((nNT - 1) / (nNT - k_cluster_g))
    
    V_region <- c_region *
      (xtx_inv %*% S_region %*% xtx_inv)
    
    out[["clst_i"]] <- list(
      v_region  = V_region,
      se_region = sqrt(diag(V_region))
    )
  }
  
  if("clst_t" %in% type){
    # -- 2. Date clustered SEs ----------------------------------------------- #
    T_s <- matrix(0, nc = nT, nr = nNT)
    
    for(i in 1:nT){
      seqN <- seq(i, nN * (nT - 1) + i, nT)
      T_s[seqN, i] <- 1
    }
    
    H_t_mat <- t(T_s) %*% H
    S_date  <- crossprod(H_t_mat)
    
    k_cluster_t <- k - nT + 1
    c_date <- (nT / (nT - 1)) *
      ((nNT - 1) / (nNT - k_cluster_t))
    
    V_date <- c_date *
      (xtx_inv %*% S_date %*% xtx_inv)
    
    out[["clst_t"]] <- list(
      v_date  = V_date,
      se_date = sqrt(diag(V_date))
    )
  }
  
  if("dk" %in% type){
    # -- 3. Driscoll-Kraay SEs ---------------------------------------------- #
    # Newey-West applied to date-clustered scores
    
    T_s <- matrix(0, nc = nT, nr = nNT)
    
    for(i in 1:nT){
      seqN <- seq(i, nN * (nT - 1) + i, nT)
      T_s[seqN, i] <- 1
    }
    
    H_t_mat <- t(T_s) %*% H
    
    T_eff   <- nrow(H_t_mat)
    hac_lag <- floor(4 * (T_eff / 100)^(2 / 9))
    
    gamma_list <- list()
    
    for(l in 0:hac_lag){
      A <- H_t_mat[(l + 1):T_eff, , drop = FALSE]
      B <- H_t_mat[1:(T_eff - l), , drop = FALSE]
      
      gamma_list[[paste0("g", l)]] <- crossprod(A, B)
    }
    
    bartlett_w <- if(hac_lag >= 1){
      sapply(1:hac_lag, function(l) 1 - l / (hac_lag + 1))
    } else {
      numeric(0)
    }
    
    S_NW <- gamma_list[["g0"]]
    
    if(hac_lag >= 1){
      for(l in 1:hac_lag){
        gn <- paste0("g", l)
        
        S_NW <- S_NW +
          bartlett_w[l] *
          (gamma_list[[gn]] + t(gamma_list[[gn]]))
      }
    }
    
    if(adj){
      k_cluster_t <- k - nT + 1
      
      c_date <- (nT / (nT - 1)) *
        ((nNT - 1) / (nNT - k_cluster_t))
      
      V_dk <- xtx_inv %*% (c_date * S_NW) %*% xtx_inv
      
    } else {
      V_dk <- xtx_inv %*% S_NW %*% xtx_inv
    }
    
    out[["dk"]] <- list(
      v_dk  = V_dk,
      se_dk = sqrt(diag(V_dk))
    )
  }
  
  if("clst_it" %in% type){
    # -- 4. Two-way clustered SEs -------------------------------------------- #
    
    # Intersection ("both")
    S_both <- crossprod(H)
    
    # Date
    T_s <- matrix(0, nc = nT, nr = nNT)
    
    for(i in 1:nT){
      seqN <- seq(i, nN * (nT - 1) + i, nT)
      T_s[seqN, i] <- 1
    }
    
    H_t_mat <- t(T_s) %*% H
    S_date  <- crossprod(H_t_mat)
    
    k_cluster_t <- k - nT + 1
    c_date <- (nT / (nT - 1)) *
      ((nNT - 1) / (nNT - k_cluster_t))
    
    # Region
    G_s <- matrix(0, nc = nN, nr = nNT)
    
    for(i in 1:nN){
      G_s[(nT * (i - 1) + 1):(nT * i), i] <- 1
    }
    
    H_g_mat  <- t(G_s) %*% H
    S_region <- crossprod(H_g_mat)
    
    k_cluster_g <- k - nN + 1
    c_region <- (nN / (nN - 1)) *
      ((nNT - 1) / (nNT - k_cluster_g))
    
    c_tw <- nNT /
      (nNT - (k_cluster_t + k_cluster_g))
    
    V_tw <- xtx_inv %*%
      (c_region * S_region +
         c_date * S_date -
         c_tw * S_both) %*%
      xtx_inv
    
    out[["clst_it"]] <- list(
      v_tw  = V_tw,
      se_tw = sqrt(diag(V_tw))
    )
  }
  
  # Construct a table with the requested SE types ---------------------------- #
  full_se_table <- do.call(
    cbind,
    lapply(out, function(v) v[[2]])
  )
  
  # Use the original `type` labels as column names
  colnames(full_se_table) <- names(out)
  
  full_se_table <- data.frame(
    params = slab,
    full_se_table
  )
  
  rownames(full_se_table) <- NULL
  
  return(
    list(
      V_and_SEs = out,
      SE_table  = full_se_table
    )
  )
}


# -----------------------------------------------------------------------------
# -- invisible merge ---------------------------------------------------------- 
# -----------------------------------------------------------------------------
# to match a series with the ids format exactly

invisible_merge <- function(x, y, by_col){
  tmp <- merge(x, y,  by = by_col, all.y = TRUE, sort = FALSE)
  tmp[, colnames(y)] <- NULL
  return(tmp)
}
