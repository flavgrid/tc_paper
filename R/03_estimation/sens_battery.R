# ============================================================================
# sens_battery.R : sensitivity of the baseline fixest estimates
# ----------------------------------------------------------------------------
# Baseline (as in hdl_est.R): 12 lags of the 8 category dummies, 12 lags of
# non-TC rain, region + date + region x calendar month FE, Driscoll-Kraay SE.
# Outcomes: headline (cat_0) and food (01.1, cat_1_1).
#
#   0. baseline, checked against hdl_est.R / fd_est.R results when present
#   1. leads (identification check: pre-shock coefficients, joint Wald)
#   2. standard errors (DK bandwidths, clusters, Newey-West, wild bootstrap)
#   3. day of the storm in the month (early/late split, shift, fractional)
#   4. fixed effects (no seasonality, region x year, trends, island x date)
#   6. sum of storms instead of the worst one (wind)
#   7. population-weighted continuous measures
#   8. multiple testing (sup-t bands, joint tests, Holm across subgroups)
#   (5. rain radius needs a rebuild of the rain stages: added later)
#
# Outputs: output/estimation/sensitivity/ (csv tables, appendix figures).
# Nothing here changes the baseline scripts or their outputs.
# Run from the repository root (in RStudio: Ctrl+Shift+S on this file).
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-fixest.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-sensitivity.R"))

SENS_DIR <- file.path(OUT_EST, "sensitivity")
dir.create(SENS_DIR, recursive = TRUE, showWarnings = FALSE)
save_sens <- function(p, name, width, height) ggsave(file.path(SENS_DIR, name), p, width = width, height = height)

RUN_BOOT <- TRUE      # wild cluster bootstrap (item 2), about a minute
H_REP    <- 3         # horizon reported in the summary tables and figure
DAY_SPLIT <- 15       # item 3a: early = peak day <= DAY_SPLIT
DAY_SHIFT <- 20       # item 3b: events after this day are moved to the next month

# ============================================================================
# DATA (same as hdl_est.R; list_df.RDS goes to SENS_DIR, not OUT_EST)
# ============================================================================
SELECT_DATA <- 1
FP <- 1; FY <- 2000; LP <- 12; LY <- 2024
P  <- 12
OUT_DIR <- SENS_DIR
source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
prep_data <- readRDS(file.path(SENS_DIR, "list_df.RDS"))
ids_df    <- prep_data$ids_df

dep <- data.frame(y1 = prep_data$depvar[, "cat_0"], y2 = prep_data$depvar_all[, "cat_1_1"])
OUTCOMES <- c(Headline = "y1", Food = "y2")

data <- build_dl_data(prep_data, dep, P = P)
data[, year := as.integer(substr(ids_df$date[match(paste(region_id, date_id),
                                     paste(ids_df$region_id, ids_df$date_id))], 1, 4))]
X <- dl_X(P); C <- dl_C(P)

# ============================================================================
# 0. BASELINE
# ============================================================================
base <- run_variant(data, "0 Baseline", "Baseline", c(X, C))
est_base <- lapply(OUTCOMES, function(y) feols(mk(y), data = data,
                   panel.id = ~ region_id + date_id, vcov = "DK"))

# same coefficients as the paper scripts (when their results are on disk)
f_hdl <- file.path(OUT_EST, "hdl_results.RDS")
if (file.exists(f_hdl)) {
  gap <- max(abs(coef(est_base$Headline) - coef(readRDS(f_hdl)$est)))
  if (gap > 1e-10) stop("Headline baseline differs from hdl_est.R (gap ", gap, ")")
  cat("Headline baseline matches hdl_est.R (gap", gap, ")\n")
}
f_fd <- file.path(OUT_EST, "fd_event_objects.RDS")
if (file.exists(f_fd)) {
  gap <- max(abs(coef(est_base$Food) - coef(readRDS(f_fd)$est)))
  if (gap > 1e-10) warning("Food baseline differs from fd_est.R (gap ", gap, ")")
  else cat("Food baseline matches fd_est.R (gap", gap, ")\n")
}
print(subset(base, h == H_REP & outcome == "Food", c(shock, est, se)))  # README: STY 1.09%, TY 0.53%, ...

res <- list(base)

# ============================================================================
# 1. LEADS
# ============================================================================
F3 <- paste0(rep(TREATMENTS, each = 3), "_f", 1:3)
res[["leads"]] <- run_variant(data, "1 Leads", "Leads 1-3 added", c(F3, X, C))

leads_tab <- do.call(rbind, lapply(names(OUTCOMES), function(o) {
  est <- feols(mk(OUTCOMES[[o]], c(F3, X, C)), data = data,
               panel.id = ~ region_id + date_id, vcov = "DK")
  b <- coef(est); V <- vcov(est)
  do.call(rbind, lapply(TREATMENTS, function(s) {
    nm <- paste0(s, "_f", 1:3)
    R  <- t(sapply(nm, function(k) as.numeric(names(b) == k)))
    w  <- wald_lin(b, V, R)
    data.frame(outcome = o, shock = s, lead = 1:3, est = b[nm], se = sqrt(diag(V)[nm]),
               wald_p = w[["p"]], row.names = NULL)
  }))
}))
write.csv(leads_tab, file.path(SENS_DIR, "leads.csv"), row.names = FALSE)

# pre-shock coefficients (leads 3..1) next to the baseline lags 0..6
lead_plot <- rbind(transform(leads_tab, h = -lead)[, c("outcome", "shock", "h", "est", "se")],
                   do.call(rbind, lapply(names(OUTCOMES), function(o) {
                     b <- coef(est_base[[o]]); V <- vcov(est_base[[o]])
                     do.call(rbind, lapply(TREATMENTS, function(s) { nm <- paste0(s, "_l", 0:6)
                       data.frame(outcome = o, shock = s, h = 0:6, est = b[nm], se = sqrt(diag(V)[nm]))}))
                   })))
p_leads <- ggplot(lead_plot, aes(h, 100 * est, colour = outcome)) +
  geom_hline(yintercept = 0, colour = "grey40") + geom_vline(xintercept = -0.5, linetype = "dotted") +
  geom_pointrange(aes(ymin = 100 * (est - 1.96 * se), ymax = 100 * (est + 1.96 * se)),
                  position = position_dodge(width = 0.5), size = 0.2) +
  facet_wrap(~ shock, ncol = 4, labeller = as_labeller(c(w1 = "TS", w2 = "STS", w3 = "TY", w4 = "STY",
             r1 = "Moderate", r2 = "Heavy", r3 = "Intense", r4 = "Torrential"))) +
  scale_colour_manual(values = c(Food = "#1F3A5F", Headline = "darkorange2"), name = NULL) +
  labs(x = "Months relative to the shock (leads < 0)", y = "Coefficient (%)") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_sens(p_leads, "sens_leads.pdf", 9, 5)

# ============================================================================
# 2. STANDARD ERRORS (same coefficients, other vcov)
# ============================================================================
VCOVS <- list(`DK, fixest default lag` = "DK",
              `DK, lag 3`  = DK(3), `DK, lag 6` = DK(6), `DK, lag 12` = DK(12),
              `Cluster region` = ~ region_id, `Cluster date` = ~ date_id,
              `Two-way region + date` = ~ region_id + date_id,
              `Newey-West (panel), lag 6` = NW(6))
res[["se"]] <- do.call(rbind, lapply(names(OUTCOMES), function(o) do.call(rbind, lapply(names(VCOVS), function(v) {
  V <- vcov(est_base[[o]], vcov = VCOVS[[v]])
  data.frame(item = "2 Standard errors", variant = v, outcome = o,
             cum_paths(coef(est_base[[o]]), V, TREATMENTS), nobs = nobs(est_base[[o]]))
}))))

if (RUN_BOOT) {   # 17 clusters: wild cluster bootstrap-t for the cumulative effects at H_REP
  b0   <- coef(est_base$Food)
  Rmat <- t(sapply(TREATMENTS, function(s) cum_row(b0, s, H_REP))); colnames(Rmat) <- names(b0)
  boot <- do.call(rbind, lapply(names(OUTCOMES), function(o)
    data.frame(outcome = o, shock = TREATMENTS, h = H_REP,
               wild_cluster_t(data, OUTCOMES[[o]], c(X, C), Rmat))))
  write.csv(boot, file.path(SENS_DIR, "se_wild_bootstrap.csv"), row.names = FALSE)
}

# ============================================================================
# 3. DAY OF THE STORM IN THE MONTH
# ----------------------------------------------------------------------------
# day = peak_day (wind, day of the storm whose in-region wind is the highest)
#       day24    (rain, day of the region-month 24h maximum)
# ============================================================================
days <- cbind(panel_cols(ids_df, "panel_wind.csv", "peak_day"),
              panel_cols(ids_df, "panel_rain.csv", "day24"))
data <- add_cols(data, ids_df, data.frame(day_w = days$peak_day, day_r = days$day24))
data[, ndays := as.integer(lubridate::days_in_month(as.Date(ids_df$date[match(paste(region_id, date_id),
                                     paste(ids_df$region_id, ids_df$date_id))])))]
day_of <- function(s) { d <- if (startsWith(s, "w")) data$day_w else data$day_r; ifelse(is.na(d), 0, d) }

# 3a. early (day <= DAY_SPLIT) vs late: 16 treatments
d3 <- copy(data); TR_EL <- c(paste0(TREATMENTS, "e"), paste0(TREATMENTS, "l"))
for (s in TREATMENTS) { d3[, paste0(s, "e") := get(s) * (day_of(s) <= DAY_SPLIT)]
                        d3[, paste0(s, "l") := get(s) * (day_of(s) >  DAY_SPLIT)] }
d3 <- relag(d3, TR_EL, P, leads = FALSE)
res[["day_split"]] <- run_variant(d3, "3 Storm day", sprintf("Early (day <= %d) / late split", DAY_SPLIT),
                                  c(lag_names(TR_EL, P), C), shocks = TR_EL)

# 3b. events after DAY_SHIFT counted in the next month
d3 <- copy(data)
for (s in TREATMENTS) { d3[, late := get(s) * (day_of(s) > DAY_SHIFT)]
  d3[, (s) := pmax(get(s) - late, shift(late, 1, fill = 0)), by = region_id] }
d3[, late := NULL]
d3 <- relag(d3, TREATMENTS, P)
res[["day_shift"]] <- run_variant(d3, "3 Storm day", sprintf("Day > %d moved to next month", DAY_SHIFT), c(X, C))

# 3c. fractional timing: share of the month left at t, the rest at t + 1
d3 <- copy(data)
for (s in TREATMENTS) d3[, (s) := as.numeric(get(s))]      # fractions, not 0/1
for (s in TREATMENTS) { d3[, fr := get(s) * pmin(1, (ndays - day_of(s) + 1) / ndays)]
  d3[, (s) := fr + shift(get(s) - fr, 1, fill = 0), by = region_id] }
d3[, fr := NULL]
d3 <- relag(d3, TREATMENTS, P)
res[["day_frac"]] <- run_variant(d3, "3 Storm day", "Fractional timing (t, t+1)", c(X, C))

# ============================================================================
# 4. FIXED EFFECTS
# ============================================================================
ISLAND <- c(NCR = "Luzon", CAR = "Luzon", `Ilocos Region` = "Luzon", `Cagayan Valley` = "Luzon",
            `Central Luzon` = "Luzon", Calabarzon = "Luzon", Mimaropa = "Luzon", `Bicol Region` = "Luzon",
            `Western Visayas` = "Visayas", `Central Visayas` = "Visayas", `Eastern Visayas` = "Visayas",
            `Zamboanga Peninsula` = "Mindanao", `Northern Mindanao` = "Mindanao", `Davao Region` = "Mindanao",
            Soccsksargen = "Mindanao", Caraga = "Mindanao", ARMM = "Mindanao")
data[, island := ISLAND[ids_df$region[match(region_id, ids_df$region_id)]]]
stopifnot(!anyNA(data$island))
data[, trend := date_id]

FES <- c(`Region + date (no region x month)`  = "region_id + date_id",
         `Baseline + region x year`           = paste(FE_BASE, "+ region_id^year"),
         `Baseline + region linear trends`    = paste(FE_BASE, "+ region_id[trend]"),
         `Island group x date instead of date` = "region_id + island^date_id + region_id^month")
res[["fe"]] <- do.call(rbind, lapply(names(FES), function(f)
  run_variant(data, "4 Fixed effects", f, c(X, C), fe = FES[[f]])))

# ============================================================================
# 6. SUM OF STORMS INSTEAD OF THE WORST ONE (wind)
# ----------------------------------------------------------------------------
# w1..w4 become the number of storms of each class in the region-month.
# Only 15 region-months have a class count above 1, so this moves little.
# ============================================================================
d6 <- copy(data)
cnt <- panel_cols(ids_df, "panel_wind.csv", c("n_TS", "n_STS", "n_TY", "n_STY"))
d6 <- add_cols(d6, ids_df, setNames(cnt, paste0("cnt_w", 1:4)))
for (k in 1:4) d6[, paste0("w", k) := get(paste0("cnt_w", k))]
d6 <- relag(d6, paste0("w", 1:4), P)
res[["sum"]] <- run_variant(d6, "6 Sum vs max", "Wind: count of storms per class", c(X, C))

# ============================================================================
# 7. POPULATION-WEIGHTED CONTINUOUS MEASURES
# ----------------------------------------------------------------------------
# wc = population-weighted wind excess above 17.5 m/s (exc_POP)
# rc = flood- and population-weighted rain excess above 200 mm (exc_POP_fl)
# One continuous shock per family. To compare with the baseline ladder, the
# effect is scaled by the mean exposure of the region-months in each category.
# ============================================================================
d7 <- copy(data)
d7 <- add_cols(d7, ids_df, data.frame(wc = panel_cols(ids_df, "panel_wind.csv", "exc_POP")[[1]],
                                      rc = panel_cols(ids_df, "panel_rain.csv", "exc_POP_fl")[[1]]))
d7 <- relag(d7, c("wc", "rc"), P, leads = FALSE)
cont <- run_variant(d7, "7 Weighted", "Pop.-weighted excess", c(lag_names(c("wc", "rc"), P), C),
                    shocks = c("wc", "rc"))
scale7 <- sapply(TREATMENTS, function(s) { v <- if (startsWith(s, "w")) d7$wc else d7$rc
  mean(v[d7[[s]] == 1], na.rm = TRUE) })
write.csv(data.frame(shock = TREATMENTS, mean_exposure = scale7),
          file.path(SENS_DIR, "weighted_scale.csv"), row.names = FALSE)
res[["weighted"]] <- do.call(rbind, lapply(TREATMENTS, function(s) {
  d <- cont[cont$shock == ifelse(startsWith(s, "w"), "wc", "rc"), ]
  d$est <- d$est * scale7[[s]]; d$se <- d$se * scale7[[s]]; d$shock <- s
  d$variant <- "Pop.-weighted excess, at category mean"; d
}))

# ============================================================================
# 8. MULTIPLE TESTING
# ============================================================================
# 8a. sup-t bands for the baseline cumulative IRFs
bands <- do.call(rbind, lapply(names(OUTCOMES), function(o) do.call(rbind, lapply(TREATMENTS, function(s)
  data.frame(outcome = o, sup_t_band(coef(est_base[[o]]), vcov(est_base[[o]]), s))))))
write.csv(bands, file.path(SENS_DIR, "mt_sup_t_bands.csv"), row.names = FALSE)
p_bands <- ggplot(bands, aes(h, 100 * est)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = 100 * lo_sup, ymax = 100 * hi_sup), fill = "grey80") +
  geom_ribbon(aes(ymin = 100 * lo_pw, ymax = 100 * hi_pw), fill = "grey60") +
  geom_line() + facet_grid(outcome ~ shock, scales = "free_y") +
  labs(x = "Months after shock", y = "Cumulative effect (%)",
       caption = "Dark: pointwise 95%. Light: simultaneous (sup-t) 95% over h = 0..12.") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
save_sens(p_bands, "mt_sup_t_bands.pdf", 12, 5)

# 8b. joint test (upper categories = 0 at H_REP) and ladder tests
UPPER <- c("w3", "w4", "r3", "r4")
joint <- do.call(rbind, lapply(names(OUTCOMES), function(o) {
  b <- coef(est_base[[o]]); V <- vcov(est_base[[o]])
  R <- t(sapply(UPPER, function(s) cum_row(b, s, H_REP)))
  lad <- function(hi, lo) { r <- cum_row(b, hi, H_REP) - cum_row(b, lo, H_REP)
    z <- sum(r * b) / sqrt(drop(r %*% V %*% r)); pnorm(z, lower.tail = FALSE) }
  data.frame(outcome = o, h = H_REP, wald_upper_zero_p = wald_lin(b, V, R)[["p"]],
             p_STY_gt_TY = lad("w4", "w3"), p_torr_gt_intense = lad("r4", "r3"))
}))
write.csv(joint, file.path(SENS_DIR, "mt_joint_tests.csv"), row.names = FALSE)

# 8c. Holm and BH across food subgroups (contributions to food) at H_REP
SELECT_DATA <- 2
source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
pd2 <- readRDS(file.path(SENS_DIR, "list_df.RDS"))
wdp <- pd2$depvar[, -1] * pd2$effwgt
sub_lab <- c("Cereals", "Meat", "Fish & seafood", "Milk, dairy & eggs", "Oils & fats",
             "Fruits & nuts", "Vegetables", "Sugar & confectionery", "Ready-made & n.e.c.")
colnames(wdp) <- paste0("yw", seq_len(ncol(wdp)))
d8 <- build_dl_data(pd2, data.frame(y1 = pd2$depvar[, "cat_food_0"]), wdp, P = P)
holm <- do.call(rbind, lapply(colnames(wdp), function(k) {
  est <- feols(mk(k), data = d8, panel.id = ~ region_id + date_id, vcov = "DK")
  d <- subset(cum_paths(coef(est), vcov(est), UPPER), h == H_REP)
  d$subgroup <- sub_lab[as.integer(sub("yw", "", k))]; d
}))
holm <- do.call(rbind, lapply(split(holm, holm$shock), function(d)
  transform(d, p_holm = p.adjust(p, "holm"), p_bh = p.adjust(p, "BH"))))
write.csv(holm, file.path(SENS_DIR, "mt_holm_food_subgroups.csv"), row.names = FALSE)

# ============================================================================
# SUMMARY: every variant, and the H_REP effects of the upper categories
# ============================================================================
all <- do.call(rbind, lapply(res, function(d) d[, c("item", "variant", "outcome", "shock", "h",
                                                    "est", "se", "p", "nobs")]))
write.csv(all, file.path(SENS_DIR, "sens_all.csv"), row.names = FALSE)

lab8 <- c(w1 = "TS", w2 = "STS", w3 = "TY", w4 = "STY",
          r1 = "Moderate", r2 = "Heavy", r3 = "Intense", r4 = "Torrential")
sm <- all[all$h == H_REP, ]
sm$shock8 <- sub("[el]$", "", sm$shock)                       # 3a: w4e, w4l -> w4
sm$variant <- ifelse(grepl("[el]$", sm$shock) & sm$item == "3 Storm day",
                     paste0(sm$variant, ifelse(endsWith(sm$shock, "e"), ": early", ": late")), sm$variant)
sm <- sm[sm$shock8 %in% UPPER, ]
sm$panel <- factor(lab8[sm$shock8], levels = lab8[UPPER])
sm$row   <- factor(paste(sm$item, "|", sm$variant), levels = rev(unique(paste(sm$item, "|", sm$variant))))
b_ref <- subset(sm, item == "0 Baseline")
p_sum <- ggplot(sm, aes(100 * est, row, colour = outcome)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_vline(data = b_ref, aes(xintercept = 100 * est, colour = outcome), linetype = "dashed", linewidth = 0.3) +
  geom_pointrange(aes(xmin = 100 * (est - 1.96 * se), xmax = 100 * (est + 1.96 * se)),
                  position = position_dodge(width = 0.6), size = 0.15) +
  facet_wrap(~ panel, ncol = 4, scales = "free_x") +
  scale_colour_manual(values = c(Food = "#1F3A5F", Headline = "darkorange2"), name = NULL) +
  labs(x = sprintf("Cumulative effect at h = %d (%%)", H_REP), y = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_sens(p_sum, "sens_summary_h3.pdf", 12, 8)

cat("sens_battery.R done. Outputs in", SENS_DIR, "\n")
