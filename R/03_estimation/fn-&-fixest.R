# ============================================================================
# fn-&-fixest.R : helpers for the fixest distributed-lag engine
# ----------------------------------------------------------------------------
#   build_dl_data()  prep_data (from A_setup.R) -> data.table with the shocks,
#                    the non-TC rain control and their lags 0..P
#   mk()             formula  y ~ shocks + controls | fixed effects
#   cum_effect()     cumulative effect sum_{l<=h} beta_l and its SE (full vcov)
#   pw_effect()      pointwise effect beta_h (defined in irf_styles.R)
# ============================================================================

TREATMENTS <- c(paste0("w", 1:4), paste0("r", 1:4))   # TS, STS, TY, STY / moderate..torrential
FE_BASE    <- "region_id + date_id + region_id^month"   # region, time, region x calendar month

# dep : data.frame of dependent variables (y1, y2, ...)
# wdp : data.frame of weighted contributions (yw...), or NULL
# P   : number of lags; leads 1..3 of the shocks are also built
build_dl_data <- function(prep_data, dep, wdp = NULL, P = 12) {
  colw <- grep("^cat_", colnames(prep_data[["wshock"]]))
  colr <- grep("^cat_", colnames(prep_data[["rshock"]]))
  trt  <- as.data.frame(cbind(prep_data[["wshock"]][, colw], prep_data[["rshock"]][, colr]))
  colnames(trt) <- TREATMENTS
  # w1..w4: max wind > 17.5 / 24.2 / 32.5 / 51 m/s; r1..r4: max 24h rain > 50 / 100 / 200 / 300 mm

  ctr <- data.frame(c1 = prep_data[["cshock"]][, "accum_ntc_AREA"])  # non-TC rainfall

  ids <- prep_data[["ids_df"]][, c("region_id", "date_id")]
  ids$month <- as.integer(format(as.Date(prep_data$ids_df$date), "%m"))

  data <- if (is.null(wdp)) data.frame(ids, dep, trt, ctr) else data.frame(ids, dep, wdp, trt, ctr)
  setDT(data)
  setorder(data, region_id, date_id)

  for (v in c(TREATMENTS, "c1")) for (l in 0:P)
    data[, paste0(v, "_l", l) := shift(get(v), l), by = region_id]
  for (v in TREATMENTS) for (l in 1:3)
    data[, paste0(v, "_f", l) := shift(get(v), -l), by = region_id]
  data
}

# regressor names for P lags
dl_X <- function(P = 12) paste0(rep(TREATMENTS, each = P + 1), "_l", 0:P)
dl_C <- function(P = 12) paste0("c1_l", 0:P)

mk <- function(y, x = c(X, C), fe = FE_BASE) {
  as.formula(paste(y, "~", paste(x, collapse = " + "), "|", fe))
}

cum_effect <- function(est, shock, H = 12) {
  b <- coef(est); V <- vcov(est)
  do.call(rbind, lapply(0:H, function(h) {
    R <- as.numeric(names(b) %in% paste0(shock, "_l", 0:h))
    e <- sum(R * b); s <- sqrt(drop(R %*% V %*% R))
    data.frame(shock = shock, h = h, est = e, se = s, p = 2 * pnorm(-abs(e / s)))
  }))
}

# all shocks stacked
cum_all_shocks <- function(est, H = 12) do.call(rbind, lapply(TREATMENTS, function(s) cum_effect(est, s, H)))

# cumulative coefficients of the total (y) and of each contribution (est_k),
# plus the residual (est_r); columns add up to the total exactly
contrib_table <- function(est, est_k, est_r, names_k, H = 12) {
  cum_all <- cum_all_shocks(est, H)
  out <- data.frame(y1 = cum_all$est)
  for (k in seq_along(est_k)) out[[names_k[k]]] <- cum_all_shocks(est_k[[k]], H)$est
  out$treatments <- cum_all$shock
  out$horizon    <- cum_all$h
  out$yres       <- cum_all_shocks(est_r, H)$est
  out
}

save_fig <- function(p, name, width, height) {
  ggsave(file.path(OUT_PAPER, name), p, width = width, height = height)
  invisible(p)
}
