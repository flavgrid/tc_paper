# ============================================================================
# event_checks.R : follow-up checks on the food event decomposition
# ----------------------------------------------------------------------------
# Needs output/estimation/fd_event_objects.RDS (written by fd_est.R).
#
#   1. region decomposition of each cumulative effect
#   2. what drives the 2008 events: food subgroups
#   3. sign of event contributions: positive vs negative weights
#   4. sub-periods (post-2008, pre-2013, post-2013, without 2008, without Haiyan window)
#   5. region x year fixed effects
#   6. 2012-2015 investigation (parked, exploratory; RUN_2012_2015 = TRUE to run)
#
# Figures and tables go to output/estimation/event_checks/.
# Previously to_modify/test12_15.R (also called F_event_checks.R).
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-fixest.R"))

RUN_2012_2015 <- FALSE
CHK_DIR <- file.path(OUT_EST, "event_checks")
dir.create(CHK_DIR, recursive = TRUE, showWarnings = FALSE)
save_chk <- function(p, name, width, height) ggsave(file.path(CHK_DIR, name), p, width = width, height = height)

obj <- readRDS(file.path(OUT_EST, "fd_event_objects.RDS"))
list2env(obj, environment())     # data, dd, X, C, P, est, W, yt, Xraw, fe, dlab, ids_df

SHOCKS    <- c(w3 = "w3", w4 = "w4", r3 = "r3", r4 = "r4")
shock_lab <- c(w3 = "Typhoon", w4 = "Super typhoon",
               r3 = "Intense rainfall", r4 = "Torrential rainfall")
H    <- 3
LAGS <- 0:H                                   # cumulative effect at h = H
sub_lab <- c(yw1 = "Cereals", yw2 = "Meat", yw3 = "Fish & seafood",
             yw4 = "Milk, dairy & eggs", yw5 = "Oils & fats", yw6 = "Fruits & nuts",
             yw7 = "Vegetables", yw8 = "Sugar & confectionery", yw9 = "Ready-made & n.e.c.")

# cumulative difference of an interaction block (e.g. ":p1215") at h = H, in pp
diff_cum <- function(est, s, suffix, H = 3) {
  R <- matrix(as.numeric(names(coef(est)) %in% paste0(s, "_l", 0:H, suffix)), 1)
  c(pp = 100 * drop(R %*% coef(est)), se = 100 * sqrt(drop(R %*% vcov(est) %*% t(R))))
}

# year, for sub-samples and region x year FE (taken from the date labels)
data[, year := as.integer(format(dlab$date[match(date_id, dlab$date_id)], "%Y"))]
dd[,   year := as.integer(format(dlab$date[match(date_id, dlab$date_id)], "%Y"))]

# event decomposition for one shock and any set of lags (lags = 0:H -> cumulative,
# lags = 1 -> lag-1 coefficient). y_t can be any residualized regressand.
decomp_event <- function(shock, lags, W, y_t, Xraw, dd, dlab) {
  CE  <- sum(colSums(W[, paste0(shock, "_l", lags), drop = FALSE] * y_t))
  own <- NULL; other <- 0
  for (l in lags) {
    k    <- paste0(shock, "_l", l)
    term <- W[, k] * y_t
    act  <- Xraw[, k] == 1
    if (any(act)) own <- rbind(own, data.frame(region_id = dd$region_id[act],
                                               event_date = dd$date_id[act] - l,
                                               lag = l, weight = W[act, k],
                                               value = term[act]))
    other <- other + sum(term[!act])
  }
  ev <- aggregate(value ~ event_date, own, sum)
  ev <- merge(ev, dlab, by.x = "event_date", by.y = "date_id")
  ev$n_regions <- sapply(ev$event_date, function(t) length(unique(own$region_id[own$event_date == t])))
  ev <- ev[order(-abs(ev$value)), ]
  ev$share     <- ev$value / CE
  ev$share_abs <- abs(ev$value) / sum(abs(ev$value))
  ev$shock     <- shock
  list(ev = ev, own = own, other = other, CE = CE)
}

res <- lapply(SHOCKS, decomp_event, lags = LAGS, W = W, y_t = yt,
              Xraw = Xraw, dd = dd, dlab = dlab)


# ============================================================================
# 1. REGION DECOMPOSITION
# ----------------------------------------------------------------------------
# Every row's piece (weight x y-tilde) is assigned to the region it belongs to.
# Regions never hit still contribute through the comparison rows. Sums to CE.
# ============================================================================
region_names <- unique(ids_df[, c("region_id", "region")])

by_region <- rbindlist(lapply(SHOCKS, function(s) {
  term <- rowSums(sweep(W[, paste0(s, "_l", LAGS), drop = FALSE], 1, yt, "*"))
  act  <- rowSums(Xraw[, paste0(s, "_l", LAGS), drop = FALSE]) > 0     # in an event window
  r    <- data.table(region_id = dd$region_id, term = term, act = act)[
    , .(total = sum(term), from_events = sum(term[act]),
        from_comparison = sum(term[!act])), by = region_id]
  r[, n_events := sapply(region_id, function(g)
    length(unique(res[[s]]$own$event_date[res[[s]]$own$region_id == g])))]
  r[, shock := s][, share := total / sum(total)]
  r
}))
by_region <- merge(by_region, region_names, by = "region_id")

# check: each shock's regions add up to its cumulative effect
by_region[, .(sum_regions = sum(total)), by = shock][
  , CE := sapply(shock, function(s) res[[s]]$CE)][]

dcast(by_region, region ~ shock, value.var = "share")   # share of each effect by region

p_region <- ggplot(by_region, aes(100 * total, reorder(region, total), fill = n_events > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_wrap(~ factor(shock_lab[shock], levels = shock_lab), ncol = 4, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "#5A8F3E", `FALSE` = "grey70"),
                    labels = c(`TRUE` = "Hit at least once", `FALSE` = "Never hit"), name = NULL) +
  labs(x = sprintf("Contribution to the cumulative effect at h = %d (pp)", H), y = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
save_chk(p_region, "region_decomposition.pdf", 10, 6)


# ============================================================================
# 2. WHAT DRIVES 2008? Event decomposition of each subgroup contribution
# ----------------------------------------------------------------------------
# Same weights W (same regressors), different regressand: the contribution of
# each food subgroup, residualized exactly like y1.
# ============================================================================
yk  <- paste0("yw", 1:9)
Dk  <- demean(as.matrix(dd[, yk, with = FALSE]), f = fe)
Ct  <- demean(as.matrix(dd[, C, with = FALSE]), f = fe)
resC <- function(A) A - Ct %*% solve(crossprod(Ct), crossprod(Ct, A))
ytk <- resC(Dk)                                          # residualized contributions

# check: the subgroup event decompositions add up to the food one (up to the residual)
res_k <- lapply(SHOCKS, function(s) lapply(yk, function(v)
  decomp_event(s, LAGS, W, ytk[, v], Xraw, dd, dlab)))

ev_sub <- rbindlist(lapply(SHOCKS, function(s) rbindlist(lapply(seq_along(yk), function(j) {
  e <- as.data.table(res_k[[s]][[j]]$ev)[, .(event_date, date, value)]
  e[, subgroup := sub_lab[yk[j]]][, shock := s]
}))))

# 2008 events: contribution of each subgroup (pp), next to the total
ev_2008 <- ev_sub[format(date, "%Y") == "2008"]
dcast(ev_2008, shock + date ~ subgroup, value.var = "value", fun.aggregate = sum)[
  , lapply(.SD, function(x) if (is.numeric(x)) round(100 * x, 3) else x)]

# same table for all events, to compare 2008 with the usual pattern
mix_all  <- ev_sub[, .(value = sum(value)), by = .(shock, subgroup)][
  , share := value / sum(value), by = shock]
mix_2008 <- ev_2008[, .(value = sum(value)), by = .(shock, subgroup)][
  , share := value / sum(value), by = shock]
cmp <- merge(mix_all[, .(shock, subgroup, all_events = round(share, 2))],
             mix_2008[, .(shock, subgroup, events_2008 = round(share, 2))],
             by = c("shock", "subgroup"), all.x = TRUE)
cmp[order(shock, -all_events)]
# If cereals carry a much larger share in 2008 than in all events, the 2008
# contributions look like the rice crisis rather than the storms.

p_2008 <- ggplot(ev_2008, aes(format(date, "%b %Y"), 100 * value, fill = subgroup)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_wrap(~ factor(shock_lab[shock], levels = shock_lab), scales = "free_x") +
  labs(x = NULL, y = "Contribution (pp)", fill = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
save_chk(p_2008, "events_2008_subgroups.pdf", 9, 5)


# ============================================================================
# 3. SIGN OF EVENT CONTRIBUTIONS
# ----------------------------------------------------------------------------
# contribution = weight x y-tilde. On rows where the shock is active the weight
# is usually positive, so the sign is that of the event's adjusted response.
# Where storms overlap, some rows get NEGATIVE weights: there a price DROP raises
# the coefficient. This splits each effect into the two parts.
# ============================================================================
sign_tab <- rbindlist(lapply(SHOCKS, function(s) {
  o <- res[[s]]$own
  data.table(shock          = s,
             CE             = res[[s]]$CE,
             pos_weight_part = sum(o$value[o$weight > 0]),
             neg_weight_part = sum(o$value[o$weight <= 0]),
             other_rows      = res[[s]]$other,
             share_rows_neg_w = mean(o$weight <= 0),
             share_absw_neg   = sum(abs(o$weight[o$weight <= 0])) / sum(abs(o$weight)))
}))
sign_tab[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)]
# share_rows_neg_w small and neg_weight_part small: event contributions can be
# read directly as the sign of each storm's price response.


# ============================================================================
# 4. SUB-PERIODS
# ----------------------------------------------------------------------------
# Lags were built on the full panel, so dropping years never changes the lags
# of the remaining months.
# ============================================================================
periods <- list(`Full sample` = TRUE,
                `Post-2008`   = quote(year >= 2009),
                `Pre-2013`    = quote(year <= 2012),
                `Post-2013`   = quote(year >= 2014),
                `Without 2008` = quote(year != 2008),
                `Without Nov 2013 - Dec 2014` = quote(!(date_id %in% 166:178)))

fit_sub <- function(cond) {
  d <- if (isTRUE(cond)) data else data[eval(cond)]
  feols(mk("y1"), data = d, panel.id = ~ region_id + date_id, vcov = "DK")
}
est_sub <- lapply(periods, fit_sub)

sub_tab <- rbindlist(lapply(names(est_sub), function(per) rbindlist(lapply(SHOCKS, function(s) {
  out <- as.data.table(cum_effect(est_sub[[per]], s, H = H))[h == H]
  out$period <- per
  out
}))))

sub_tab$n_events <- mapply(function(pp, ss) {
  cond <- periods[[pp]]
  d <- if (isTRUE(cond)) data else data[eval(cond)]
  sum(d[[ss]] == 1, na.rm = TRUE)
}, sub_tab$period, sub_tab$shock)

dcast(sub_tab, period ~ shock, value.var = "est")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(100 * x, 2) else x)]

p_sub <- ggplot(sub_tab, aes(100 * est, factor(period, levels = rev(names(periods))))) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = 100 * (est - 1.96 * se), xmax = 100 * (est + 1.96 * se)),
                 height = 0, linewidth = 0.5) +
  geom_point(size = 1.8) +
  facet_wrap(~ factor(shock_lab[shock], levels = shock_lab), ncol = 4, scales = "free_x") +
  labs(x = sprintf("Cumulative effect on food prices at h = %d (%%)", H), y = NULL) +
  theme_minimal(base_size = 9)
save_chk(p_sub, "subperiods.pdf", 10, 4)


# ============================================================================
# 5. REGION x YEAR FIXED EFFECTS
# ----------------------------------------------------------------------------
# Absorbs any region-specific shock at the yearly level (2008 crisis hitting
# regions differently, COVID, local policy...). Storms are identified from
# their timing within the year.
# ============================================================================
FE_RY  <- "region_id + date_id + region_id^month + region_id^year"
est_ry <- feols(mk("y1", fe = FE_RY), data = data,
                panel.id = ~ region_id + date_id, vcov = "DK")

ry_tab <- rbindlist(list(
  rbindlist(lapply(SHOCKS, function(s) as.data.table(cum_effect(est, s))[, spec := "Baseline"])),
  rbindlist(lapply(SHOCKS, function(s) as.data.table(cum_effect(est_ry, s))[, spec := "Region x year FE"]))))

p_ry <- ggplot(ry_tab, aes(h, 100 * est, colour = spec, fill = spec)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_ribbon(aes(ymin = 100 * (est - 1.96 * se), ymax = 100 * (est + 1.96 * se)),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~ factor(shock_lab[shock], levels = shock_lab), ncol = 2) +
  scale_colour_manual(values = c(Baseline = "#1F3A5F", `Region x year FE` = "#B03A2E"), name = NULL) +
  scale_fill_manual(values = c(Baseline = "#1F3A5F", `Region x year FE` = "#B03A2E"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Months after shock", y = "Cumulative effect on food prices (%)") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
save_chk(p_ry, "region_x_year_fe.pdf", 8, 6)

write.csv(sub_tab, file.path(CHK_DIR, "subperiods.csv"), row.names = FALSE)
write.csv(sign_tab, file.path(CHK_DIR, "sign_of_contributions.csv"), row.names = FALSE)
write.csv(by_region, file.path(CHK_DIR, "region_decomposition.csv"), row.names = FALSE)


# ============================================================================
# 6. 2012-2015 INVESTIGATION (parked)
# ----------------------------------------------------------------------------
# Weaker TY and rain responses in 2012-2015; every explanation tested so far
# is ruled out. Kept for later, not part of the paper yet.
# ============================================================================
if (RUN_2012_2015) {
  ev_1215 <- ev_sub[format(date, "%Y") %in% as.character(2012:2015)]
  mix_1215 <- ev_1215[, .(value = sum(value)), by = .(shock, subgroup)][
    , share := value / sum(value), by = shock]
  merge(mix_all[, .(shock, subgroup, all_events = round(share, 2))],
        mix_1215[, .(shock, subgroup, events_1215 = round(100 * value, 3))],  # pp, sign matters here
        by = c("shock", "subgroup"))[order(shock, events_1215)]

  key   <- paste(dd$region_id, dd$date_id)
  yt_of <- setNames(yt, key)

  events <- unique(rbindlist(lapply(names(res), function(s)
    data.table(shock = s, region_id = res[[s]]$own$region_id,
               event_date = res[[s]]$own$event_date))))

  events[, window_yt := mapply(function(r, t) sum(yt_of[paste(r, t:(t + H))], na.rm = TRUE),
                               region_id, event_date)]
  events[, date := dlab$date[match(event_date, dlab$date_id)]]
  events[, period := fifelse(year(date) %in% 2012:2015, "2012-2015", "other years")]

  # mean adjusted response over the window, in pp
  events[, .(mean_pp = round(100 * mean(window_yt), 3), n = .N), by = .(shock, period)][order(shock)]

  ggplot(events, aes(date, 100 * window_yt, colour = shock)) +
    annotate("rect", xmin = as.Date("2012-01-01"), xmax = as.Date("2015-12-31"),
             ymin = -Inf, ymax = Inf, alpha = 0.08) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_point(alpha = 0.7) +
    facet_wrap(~ shock, ncol = 1) +
    labs(x = NULL, y = sprintf("Adjusted food inflation, months 0-%d after the storm (pp)", H)) +
    theme_minimal(base_size = 9) + theme(legend.position = "none")


  dt <- as.data.table(dd)[, .(region_id, date_id, y1)]
  nat_other <- function(r, months) {               # mean inflation of the other regions
    dt[date_id %in% months & region_id != r, sum(y1) / uniqueN(region_id)]
  }
  y_of <- setNames(dd$y1, key)

  events[, window_raw   := mapply(function(r, t) sum(y_of[paste(r, t:(t + H))], na.rm = TRUE),
                                  region_id, event_date)]
  events[, window_other := mapply(function(r, t) nat_other(r, t:(t + H)), region_id, event_date)]
  events[, raw_gap := window_raw - window_other]   # hit region minus other regions, pp over the window

  events[, .(raw_gap_pp = round(100 * mean(raw_gap), 3),
             adjusted_pp = round(100 * mean(window_yt), 3)), by = .(shock, period)][order(shock)]


  haiyan_regions <- unique(res$w4$own$region_id[res$w4$own$event_date == 166])   # Nov 2013

  neg_1215 <- rbindlist(lapply(c("w3", "r3", "r4"), function(s) {
    o <- as.data.table(res[[s]]$own)[, .(value = sum(value)), by = .(region_id, event_date)]
    o[, shock := s]
  }))
  neg_1215[, date := dlab$date[match(event_date, dlab$date_id)]]
  neg_1215 <- neg_1215[year(date) %in% 2012:2015]
  neg_1215[, in_haiyan_window := region_id %in% haiyan_regions & event_date %in% 166:178]

  neg_1215[, .(total_pp = round(100 * sum(value), 3), n = .N), by = .(shock, in_haiyan_window)]


  data[, p1215 := as.integer(year %in% 2012:2015)]
  Xint <- paste0(X, ":p1215")
  est_int <- feols(mk("y1", x = c(X, Xint, C)), data = data,
                   panel.id = ~ region_id + date_id, vcov = "DK")

  # cumulative difference (2012-2015 minus other years) at h = H, per shock
  for (s in c("w3", "w4", "r3", "r4")) {
    R <- matrix(as.numeric(names(coef(est_int)) %in% paste0(s, "_l", 0:H, ":p1215")), 1)
    b <- drop(R %*% coef(est_int)); se <- sqrt(drop(R %*% vcov(est_int) %*% t(R)))
    cat(s, ": diff =", round(100 * b, 2), "pp, se =", round(100 * se, 2), "\n")
  }


  dd_y <- as.data.table(dd)
  # events per year and category
  dd_y[, lapply(.SD, function(v) sum(v == 1)), by = year, .SDcols = c("w1", "w2", "w3", "w4", "r3", "r4")][order(year)]
  # cross-regional dispersion of monthly food inflation, by year (pp)
  dd_y[, .(sd_regions = sd(y1)), by = .(year, date_id)][, .(mean_sd_pp = round(100 * mean(sd_regions), 3)), by = year][order(year)]
  # persistence: autocorrelation of regional food inflation, by year
  dd_y[order(region_id, date_id), y1_lag := shift(y1), by = region_id][
    , .(ac1 = round(cor(y1, y1_lag, use = "complete.obs"), 2)), by = year][order(year)]


  events[, `:=`(month = month(date), region = region_names$region[match(region_id, region_names$region_id)])]
  events[shock == "w3", .N, by = .(period, region)][order(period, -N)]
  events[shock == "w3", .N, by = .(period, month)][order(period, month)]




  data[, p1617 := as.integer(year %in% 2016:2017)]
  est_split <- feols(mk("y1", x = c(X, paste0(X, ":p1215"), paste0(X, ":p1617"), C)), data = data,
                     panel.id = ~ region_id + date_id, vcov = "DK")
  sapply(c("w3", "r3", "r4"), function(s) c(p1215 = diff_cum(est_split, s, ":p1215"),
                                            p1617 = diff_cum(est_split, s, ":p1617")))




  # -- national food index: one row per month -----------------------------------
  phl <- as.data.frame(read_excel(file.path(EST_IN, "phl_foodcpi_clevel.xlsx")))
  phl[phl == ".."] <- NA
  nat <- data.frame(date   = sort(unique(as.Date(ids_df$date))),  # adapt if the file has its own dates
                    food   = as.numeric(phl$cat_food_0)[seq_len(length(unique(ids_df$date)))],
                    cereal = as.numeric(phl$cat_food_1)[seq_len(length(unique(ids_df$date)))])
  # Check that rows and dates line up: head(nat), and nat around 2008 should show the rice spike

  # -- pre-storm state: national inflation over the previous 12 months -----------
  lagk <- function(x, k) c(rep(NA, k), head(x, -k))
  nat$state_food   <- log(lagk(nat$food, 1))   - log(lagk(nat$food, 13))
  nat$state_cereal <- log(lagk(nat$cereal, 1)) - log(lagk(nat$cereal, 13))

  data[, date := dlab$date[match(date_id, dlab$date_id)]]
  data <- merge(data, nat[, c("date", "state_food", "state_cereal")], by = "date", all.x = TRUE)
  setorder(data, region_id, date_id)

  # standardize: coefficients are per 1 SD of national food inflation
  STATE <- "state_food"                              # or "state_cereal"
  data[, st := (get(STATE) - mean(get(STATE), na.rm = TRUE)) / sd(get(STATE), na.rm = TRUE)]

  # -- shock x state, built at the storm date, then lagged -----------------------
  SH <- c("w3", "w4", "r3", "r4")
  for (v in SH) {
    data[, paste0(v, "_st") := get(v) * st]
    for (l in 0:P) data[, paste0(v, "_st_l", l) := shift(get(paste0(v, "_st")), l), by = region_id]
  }
  Xst <- paste0(rep(SH, each = P + 1), "_st_l", 0:P)

  est_state <- feols(mk("y1", x = c(X, Xst, C)), data = data,
                     panel.id = ~ region_id + date_id, vcov = "DK")

  cum_sel <- function(est, names_vec) {
    R <- matrix(as.numeric(names(coef(est)) %in% names_vec), 1)
    c(pp = 100 * drop(R %*% coef(est)), se = 100 * sqrt(drop(R %*% vcov(est) %*% t(R))))
  }
  # effect at average state, and change per 1 SD of national food inflation (h = H)
  sapply(SH, function(s) c(at_mean  = cum_sel(est_state, paste0(s, "_l", 0:H)),
                           per_1sd  = cum_sel(est_state, paste0(s, "_st_l", 0:H))))

  # -- does it explain 2012-2015? add the period interaction ---------------------
  est_both <- feols(mk("y1", x = c(X, Xst, paste0(X, ":p1215"), C)), data = data,
                    panel.id = ~ region_id + date_id, vcov = "DK")
  sapply(c("w3", "r3", "r4"), function(s) diff_cum(est_both, s, ":p1215"))


  south <- c("Western Visayas", "Central Visayas", "Eastern Visayas", "Zamboanga Peninsula",
             "Northern Mindanao", "Davao Region", "Soccsksargen", "Caraga", "ARMM")
  data[, vm := as.integer(region_names$region[match(region_id, region_names$region_id)] %in% south)]

  est_geo <- feols(mk("y1", x = c(X, paste0(X, ":vm"), paste0(X, ":p1215"), C)), data = data,
                   panel.id = ~ region_id + date_id, vcov = "DK")
  sapply(c("w3", "r3", "r4"), function(s) rbind(vm    = diff_cum(est_geo, s, ":vm"),
                                                p1215 = diff_cum(est_geo, s, ":p1215")))
}
