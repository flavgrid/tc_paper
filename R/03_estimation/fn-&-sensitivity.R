# ============================================================================
# fn-&-sensitivity.R : helpers for the sensitivity battery (sens_battery.R)
# ----------------------------------------------------------------------------
# Needs fn-&-fixest.R (TREATMENTS, FE_BASE, mk, dl_X, dl_C).
#
#   panel_cols()      columns of a raw est_inputs panel, aligned with ids_df
#   add_cols()        merge such columns into the estimation data.table
#   relag()           (re)build lags 0..P and leads 1..3 of base columns
#   cum_paths()       cumulative effects h = 0..H from any (b, V)
#   run_variant()     one specification, headline and food, cumulative effects
#   wald_lin()        Wald test of R b = 0
#   sup_t_band()      simultaneous band for one cumulative IRF
#   wild_cluster_t()  wild cluster bootstrap-t (Webb weights) for R b, by region
# ============================================================================

# -- data helpers --------------------------------------------------------------

# columns `cols` of est_inputs/<file>, in the row order of ids_df (region, date)
panel_cols <- function(ids_df, file, cols) {
  p <- read.csv(file.path(EST_IN, file), stringsAsFactors = FALSE)
  p$date <- sprintf("%04d-%02d-01", p$year, p$month)
  m <- match(paste(ids_df$region, ids_df$date), paste(p$region, p$date))
  if (anyNA(m)) stop(file, ": some region-months of the estimation sample are missing")
  p[m, cols, drop = FALSE]
}

# add columns (a data.frame aligned with ids_df) to the estimation data.table
add_cols <- function(data, ids_df, new) {
  new <- data.table(region_id = ids_df$region_id, date_id = ids_df$date_id, new)
  out <- merge(data, new, by = c("region_id", "date_id"), all.x = TRUE, sort = FALSE)
  setorder(out, region_id, date_id)
  out
}

# lags 0..P (and leads 1..3) of base columns `vars`, by region
relag <- function(data, vars, P = 12, leads = TRUE) {
  old <- intersect(names(data), c(lag_names(vars, P), paste0(rep(vars, each = 3), "_f", 1:3)))
  if (length(old)) data[, (old) := NULL]        # rebuilt with the type of the new base columns
  for (v in vars) {
    for (l in 0:P) data[, paste0(v, "_l", l) := shift(get(v), l), by = region_id]
    if (leads) for (l in 1:3) data[, paste0(v, "_f", l) := shift(get(v), -l), by = region_id]
  }
  data
}

lag_names <- function(vars, P = 12) paste0(rep(vars, each = P + 1), "_l", 0:P)

# -- effects -------------------------------------------------------------------

# cumulative effect sum_{l<=h} b_l and its SE, for each shock in `shocks`
cum_paths <- function(b, V, shocks, H = 12) {
  do.call(rbind, lapply(shocks, function(s) do.call(rbind, lapply(0:H, function(h) {
    R <- as.numeric(names(b) %in% paste0(s, "_l", 0:h))
    e <- sum(R * b); se <- sqrt(drop(R %*% V %*% R))
    data.frame(shock = s, h = h, est = e, se = se, p = 2 * pnorm(-abs(e / se)))
  }))))
}

# one specification for each outcome; `vcov` is anything feols accepts
run_variant <- function(data, item, label, x, fe = FE_BASE, vcov = "DK",
                        shocks = TREATMENTS, outcomes = OUTCOMES, H = 12) {
  do.call(rbind, lapply(names(outcomes), function(o) {
    est <- feols(mk(outcomes[[o]], x, fe), data = data,
                 panel.id = ~ region_id + date_id, vcov = vcov)
    d <- cum_paths(coef(est), vcov(est), shocks, H)
    data.frame(item = item, variant = label, outcome = o, d, nobs = nobs(est))
  }))
}

# Wald test of R b = 0 (R: one row per restriction, columns named like b)
wald_lin <- function(b, V, R) {
  Rb <- R %*% b
  W  <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  c(stat = W, df = nrow(R), p = pchisq(W, nrow(R), lower.tail = FALSE))
}

# row vector selecting the cumulative effect of `shock` at horizon h
cum_row <- function(b, shock, h) as.numeric(names(b) %in% paste0(shock, "_l", 0:h))

# simultaneous (sup-t) band for the cumulative IRF of one shock, h = 0..H
# (Montiel Olea and Plagborg-Moller 2019), by simulation from N(b, V)
sup_t_band <- function(b, V, shock, H = 12, level = 0.95, ndraw = 1e5, seed = 1) {
  R  <- t(sapply(0:H, function(h) cum_row(b, shock, h)))
  Vc <- R %*% V %*% t(R); se <- sqrt(diag(Vc))
  set.seed(seed)
  z  <- matrix(rnorm(ndraw * (H + 1)), ndraw) %*% chol(Vc)
  cv <- quantile(apply(abs(sweep(z, 2, se, "/")), 1, max), level)
  e  <- drop(R %*% b)
  data.frame(shock = shock, h = 0:H, est = e, se = se, crit_sup = unname(cv),
             lo_sup = e - cv * se, hi_sup = e + cv * se,
             lo_pw = e - 1.96 * se, hi_pw = e + 1.96 * se)
}

# -- wild cluster bootstrap ------------------------------------------------------
# Unrestricted wild cluster bootstrap-t (Webb 6-point weights) for linear
# combinations R b, clustering by region, on the FWL-demeaned regression (same
# coefficients as feols). Rmat: one row per combination, columns = c(x).
# Returns the estimate, the CR1 SE and the bootstrap p-value of each row.
wild_cluster_t <- function(data, y, x, Rmat, B = 9999, seed = 1) {
  dd <- data[complete.cases(data[, c(y, x), with = FALSE])]
  fe <- dd[, .(region_id, date_id, rm = paste(region_id, month))]
  D  <- demean(as.matrix(dd[, c(y, x), with = FALSE]), f = fe)
  yt <- D[, 1]; Xt <- D[, -1, drop = FALSE]
  g  <- dd$region_id; G <- length(unique(g)); N <- nrow(Xt); K <- ncol(Xt)
  XtXi <- solve(crossprod(Xt))
  b  <- drop(XtXi %*% crossprod(Xt, yt)); u <- yt - drop(Xt %*% b)
  S  <- rowsum(Xt * u, g)                                   # G x K cluster scores
  ssc <- G / (G - 1) * (N - 1) / (N - K)
  webb <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
  set.seed(seed)
  v  <- matrix(sample(webb, G * B, replace = TRUE), G, B)   # one weight per region and draw
  db <- XtXi %*% crossprod(S, v)                            # K x B: b* - b
  XgX <- lapply(split(seq_len(N), g), function(i) crossprod(Xt[i, , drop = FALSE]))
  t(apply(Rmat[, colnames(Xt), drop = FALSE], 1, function(r) {
    a   <- drop(XtXi %*% r)
    sg  <- drop(S %*% a)                                    # G: a' X_g' u_g
    M   <- t(sapply(XgX, function(m) drop(a %*% m)))        # G x K: a' X_g' X_g
    est <- sum(r * b); se <- sqrt(ssc * sum(sg^2))
    sc  <- sg * v - M %*% db                                # G x B bootstrap scores
    t_b <- drop(r %*% db) / sqrt(ssc * colSums(sc^2))
    c(est = est, se_cr1 = se, p_boot = mean(abs(t_b) >= abs(est / se)))
  }))
}
