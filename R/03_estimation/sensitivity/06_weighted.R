# ============================================================================
# 06_weighted.R : item 7, weighted measures (food)
# ----------------------------------------------------------------------------
#   7a descriptive comparison; 7b strict (area-share) categories;
#   7c population exposure bins within the upper classes
# Needs sens_data.RDS from 00_data_baseline.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/sensitivity/fn-&-sens.R"))
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")
list2env(readRDS(file.path(OUT_DIR, "sens_data.RDS")), envir = globalenv())

ALT_WIND <- "wind_share10"            # alt panels (NULL = skip)
ALT_RAIN <- "rain_share10"            # built by alt_measures/run_alt_measures.R

# ============================================================================
# 8. ITEM 7: WEIGHTED MEASURES, descriptive comparison (no regression)
# ============================================================================

# Do weights carry information

wv <- c("wind_max", "frac_AREA", "frac_POP", "frac_HUB", "exc_AREA", "exc_POP", "exc_HUB")
rv <- c("rmax24", "int_AREA", "int_POP", "int_HUB", "exc_AREA", "exc_POP", "exc_HUB",
        "int_AREA_fl", "int_POP_fl", "exc_AREA_fl", "exc_POP_fl")

# -- 1. rank correlations, on exposed region-months only -----------------------
# (zeros everywhere else would inflate every correlation)
pw_hit <- pw[pw$wind_max >= 17.5, ]                                   # TS or above
pr_hit <- pr[rowSums(pr[, c("cat_moderate", "cat_heavy", "cat_intense", "cat_torrential")]) > 0, ]
round(cor(pw_hit[, wv], method = "spearman"), 2)
round(cor(pr_hit[, rv], method = "spearman"), 2)

# -- 2. same treated months? ----------------------------------------------------
# take the N region-months the baseline calls "upper" (TY/STY; intense/torrential),
# rank all region-months by each measure, and check how many of the baseline
# upper months are also in that measure's top N
up_w <- pw$cat_TY + pw$cat_STY > 0
up_r <- pr$cat_intense + pr$cat_torrential > 0
overlap <- function(df, up, vars) sapply(vars, function(m) {
  top <- rank(-df[[m]], ties.method = "first") <= sum(up)
  mean(top[up])
})
round(overlap(pw, up_w, wv), 2)        # 1 = same months as the baseline
round(overlap(pr, up_r, rv), 2)

# # -- 3. the months that switch, for one measure --------------------------------
# m <- "exc_AREA"                                   # pick the measure to inspect
# top <- rank(-pw[[m]], ties.method = "first") <= sum(up_w)
# pw[top & !up_w, c("region", "year", "month", "wind_max", m)]   # in by weights, out of baseline
# pw[!top & up_w, c("region", "year", "month", "wind_max", m)]   # baseline upper, dropped by weights

# ============================================================================
# 9. ITEM 7b: STRICT (AREA-SHARE) CATEGORIES, upper classes pooled (food)
# ----------------------------------------------------------------------------
# The alt dummies go into *_a columns only: w1..r4 stay the baseline ones,
# so sections 2-8 are never affected. wu/ru = TY+STY, intense+torrential.
# ============================================================================

if (!is.null(ALT_WIND)) {
  pwa <- read.csv(file.path(EST_IN, "alt", ALT_WIND, "panel_wind.csv")); ia <- match(key_d, key_of(pwa))
  stopifnot(!anyNA(ia))
  data$w1_a <- pwa$cat_TS[ia]; data$w2_a <- pwa$cat_STS[ia]
  data$wu_a <- pwa$cat_TY[ia] + pwa$cat_STY[ia]
}
if (!is.null(ALT_RAIN)) {
  pra <- read.csv(file.path(EST_IN, "alt", ALT_RAIN, "panel_rain.csv")); ia <- match(key_d, key_of(pra))
  stopifnot(!anyNA(ia))
  data$r1_a <- pra$cat_moderate[ia]; data$r2_a <- pra$cat_heavy[ia]
  data$ru_a <- pra$cat_intense[ia] + pra$cat_torrential[ia]
}

alt_vars <- intersect(c("w1_a", "w2_a", "wu_a", "r1_a", "r2_a", "ru_a"), names(data))
for (v in alt_vars) for (l in 0:P)
  data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]

# -- models: baseline vs strict, same rule for both hazards ---------------------
stopifnot(!is.null(ALT_WIND), !is.null(ALT_RAIN))
P_SETS <- list(`Baseline` = c("w1",   "w2",   "wu",   "r1",   "r2",   "ru"),
               `Strict`   = c("w1_a", "w2_a", "wu_a", "r1_a", "r2_a", "ru_a"))

est_strict <- lapply(P_SETS, function(v)
  feols(as.formula(paste("y2 ~", paste(c(lagn(v), C), collapse = " + "), "|", FE)),
        data = data, panel.id = ~ region_id + date_id, vcov = "DK"))

# -- table: pooled upper classes at h = 1, 3, 6 ----------------------------------

H_ALT <- c(1, 3, 6)
tab_strict <- rbind(
  t(sapply(names(P_SETS), function(m) sapply(H_ALT, function(h) cell_s(est_strict[[m]], P_SETS[[m]][3], h)))),
  t(sapply(names(P_SETS), function(m) sapply(H_ALT, function(h) cell_s(est_strict[[m]], P_SETS[[m]][6], h)))))
rownames(tab_strict) <- c(paste("Upper wind (TY+STY),", names(P_SETS)),
                          paste("Upper rain (int.+torr.),", names(P_SETS)))
colnames(tab_strict) <- paste0("h=", H_ALT)
print(noquote(tab_strict))

# treated region-months behind each pooled class
sapply(intersect(c("wu", "wu_a", "ru", "ru_a"), names(data)), function(v) sum(data[[v]]))


# -- figure: cumulative IRFs h = 0..12, pooled upper classes, by model ------------
dS <- do.call(rbind, lapply(names(P_SETS), function(m) rbind(
  data.frame(panel = "Upper wind (TY + STY)",             model = m, cum_path(est_strict[[m]], P_SETS[[m]][3])),
  data.frame(panel = "Upper rain (intense + torrential)", model = m, cum_path(est_strict[[m]], P_SETS[[m]][6])))))
dS$model <- factor(dS$model, levels = names(P_SETS))
dS$panel <- factor(dS$panel, levels = unique(dS$panel))

pS <- ggplot(dS, aes(h, est, colour = model, fill = model)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.10, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_manual(values = c("black", "#1F78B4", "#E66101", "#7B3294")[seq_along(P_SETS)]) +
  scale_fill_manual(values   = c("black", "#1F78B4", "#E66101", "#7B3294")[seq_along(P_SETS)]) +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  labs(x = "Months after shock", y = "Cumulative effect on food prices (%)", colour = NULL, fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
print(pS)

v_lab <- c(paste0(rep(c("wu", "wu_a"), each = 5), "_l", 0:4),
           paste0(rep(c("ru", "ru_a"), each = 5), "_l", 0:4))
dict_lag <- setNames(paste0(rep(c("Upper wind", "Upper rain"), each = 10), ", lag ", 0:4), v_lab)

etable(est_strict, keep = "%^(wu|ru)(_a)?_l[0-4]$", dict = dict_lag, digits = 4)

# ============================================================================
# 10. ITEM 7c: POPULATION EXPOSURE WITHIN THE UPPER CLASSES (food)
# ----------------------------------------------------------------------------
# swu / sru = share of the region's population at >= 32.5 m/s / >= 200 mm
# (ps_* columns of the alt panels, read in section 9). A linear share is
# dominated by a few high-share events (leverage check below), so exposure
# enters as bins within the upper classes: <= 1%, 1-10%, > 10% of population.
# ============================================================================
stopifnot("ps_TY" %in% names(pwa), "ps_intense" %in% names(pra))   # rebuild the alt panels if not
data$swu <- pwa$ps_TY[match(key_d, key_of(pwa))]
data$sru <- pra$ps_intense[match(key_d, key_of(pra))]

# -- leverage: share of the post-FE variation in the 5 largest observations ----
fe_dm <- data[, .(region_id, date_id, rm = paste(region_id, month))]
lev5  <- function(v) { d2 <- sort(drop(demean(data[[v]], f = fe_dm))^2, decreasing = TRUE)
sum(d2[1:5]) / sum(d2) }
round(sapply(c("swu", "wu", "sru", "ru"), lev5), 3)

# -- 4. binned exposure within the upper classes (no linearity, no leverage) ---
stopifnot(all((data$swu > 0) <= data$wu), all((data$sru > 0) <= data$ru))
data$wu_s1 <- as.integer(data$wu == 1 & data$swu <= 0.01)                    # <= 1% of population
data$wu_s2 <- as.integer(data$wu == 1 & data$swu >  0.01 & data$swu <= 0.10) # 1-10%
data$wu_s3 <- as.integer(data$wu == 1 & data$swu >  0.10)                    # > 10%
data$ru_s1 <- as.integer(data$ru == 1 & data$sru <= 0.01)
data$ru_s2 <- as.integer(data$ru == 1 & data$sru >  0.01 & data$sru <= 0.10)
data$ru_s3 <- as.integer(data$ru == 1 & data$sru >  0.10)
stopifnot(all(data$wu_s1 + data$wu_s2 + data$wu_s3 == data$wu),
          all(data$ru_s1 + data$ru_s2 + data$ru_s3 == data$ru))
BINS <- c("wu_s1", "wu_s2", "wu_s3", "ru_s1", "ru_s2", "ru_s3")
for (v in BINS) for (l in 0:P)
  data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]

est_bins <- feols(as.formula(paste("y2 ~", paste(c(lagn(c("w1", "w2", "wu_s1", "wu_s2", "wu_s3",
                                                          "r1", "r2", "ru_s1", "ru_s2", "ru_s3")), C),
                                                 collapse = " + "), "|", FE)),
                  data = data, panel.id = ~ region_id + date_id, vcov = "DK")


tab_bins <- rbind(
  `Wind, <= 1% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "wu_s1", h)),
  `Wind, 1-10% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "wu_s2", h)),
  `Wind, > 10% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "wu_s3", h)),
  `Wind, >10% - <=1%` = sapply(H_ALT, function(h) cum_diff(est_bins, "wu_s3", "wu_s1", h)),
  `Rain, <= 1% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "ru_s1", h)),
  `Rain, 1-10% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "ru_s2", h)),
  `Rain, > 10% pop`  = sapply(H_ALT, function(h) cell_s(est_bins, "ru_s3", h)),
  `Rain, >10% - <=1%` = sapply(H_ALT, function(h) cum_diff(est_bins, "ru_s3", "ru_s1", h)))
colnames(tab_bins) <- paste0("h=", H_ALT)
print(noquote(tab_bins))
sapply(BINS, function(v) sum(data[[v]]))
