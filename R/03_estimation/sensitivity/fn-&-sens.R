# ============================================================================
# fn-&-sens.R : helpers shared by the sensitivity scripts (moved from leads.R)
# ============================================================================

# -- key "region yyyy-mm-01" of a panel_wind / panel_rain table ----------------
key_of <- function(p) paste(p$region, sprintf("%04d-%02d-01", p$year, p$month))

# -- names of lags 0..P of a set of variables ---------------------------------
lagn <- function(v) paste0(rep(v, each = P + 1), "_l", 0:P)

# -- cumulative effect of a set of regressor families, h = 0..12, with SE ------
# vars = "wu" -> sum of wu lags; vars = c("wu", "wu_late") -> late storms
cum_path <- function(est, vars, H = 12) {
  b <- coef(est); V <- vcov(est)
  do.call(rbind, lapply(0:H, function(h) {
    r <- as.numeric(names(b) %in% paste0(rep(vars, each = h + 1), "_l", 0:h))
    data.frame(h = h, est = 100 * sum(r * b), se = 100 * sqrt(drop(r %*% V %*% r)))
  }))
}

# -- cumulative effect of one shock at horizon h, with SE and p-value ---------
cum_tab <- function(est, s, h) {
  b  <- coef(est); r <- as.numeric(names(b) %in% paste0(s, "_l", 0:h))
  bh <- sum(r * b); seh <- sqrt(drop(r %*% vcov(est) %*% r))
  p  <- 2 * pt(-abs(bh / seh), df = degrees_freedom(est, "t"))
  data.frame(b = 100 * bh, se = 100 * seh, p = p)
}

# -- cumulative difference s1 - s2 at horizon h, formatted with stars ---------
cum_diff <- function(est, s1, s2, h) {       # cumulative s1 - s2, with stars
  b <- coef(est); r <- as.numeric(names(b) %in% paste0(s1, "_l", 0:h)) -
    as.numeric(names(b) %in% paste0(s2, "_l", 0:h))
  bh <- sum(r * b); seh <- sqrt(drop(r %*% vcov(est) %*% r))
  p  <- 2 * pt(-abs(bh / seh), df = degrees_freedom(est, "t"))
  sprintf("%.2f%s (%.2f)", 100 * bh, stars(p), 100 * seh)
}

# -- significance stars and formatted cells -----------------------------------
stars <- function(p) as.character(cut(p, c(-Inf, .01, .05, .10, Inf), c("***", "**", "*", "")))
cell_s <- function(est, s, h) { d <- cum_tab(est, s, h); sprintf("%.2f%s (%.2f)", d$b, stars(d$p), d$se) }
