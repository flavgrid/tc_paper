# ============================================================================
# leads.R : sensitivity battery around the baseline (fixest)
# ----------------------------------------------------------------------------
#   0. options          (switches: run the WCR bootstrap or not)
#   1. data             (all variables, then lags and leads)
#   2. baseline regression (saved)
#   3. item 1: leads
#   4. item 2: alternative SEs (DK lags; WCR by region if RUN_WCR)
#   5. item 3: storm day in the month
#   6. item 4: fixed-effect structure
#   7. item 6: sum vs max of events
#   8. item 7a: weighted measures, descriptive (no regression)
#   9. item 7b: strict (area-share) categories, from est_inputs/alt/
# Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))   # cal_make, packr, ... used by A_setup.R
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")      # list_df.RDS and results go here
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 0. OPTIONS
# ============================================================================
RUN_WCR <- FALSE                      # TRUE: wild cluster restricted bootstrap (slow)
B_WCR   <- 9999                       # bootstrap draws
set.seed(20261210)

SELECT_DATA <- 1                      # headline + divisions (as in hdl_est.R)
FP <- 1; FY <- 2000; LP <- 12; LY <- 2024
P   <- 12                             # lags 0..P
FL  <- 3                              # leads 1..FL
CUT <- 17                             # last day of PSA's second price collection (15th-17th)
FE  <- "region_id + date_id + region_id^month"

ALT_WIND <- "wind_share10"            # alt panels for section 9 only (NULL = skip)
ALT_RAIN <- "rain_share10"            # built by alt_measures/run_alt_measures.R

# ============================================================================
# 1. DATA
# ============================================================================
source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
prep_data <- readRDS(file.path(OUT_DIR, "list_df.RDS"))

# -- identifiers ---------------------------------------------------------------
ids <- prep_data$ids_df
data <- data.frame(region_id = ids$region_id,
                   date_id   = ids$date_id,
                   month     = as.integer(format(as.Date(ids$date), "%m")))

# -- dependent variables: monthly log changes ----------------------------------
data$y1 <- prep_data$depvar[, "cat_0"]          # headline
data$y2 <- prep_data$depvar_all[, "cat_1_1"]    # food (01.1)

# -- shocks: worst category of the region-month (dummies) ----------------------
data$w1 <- prep_data$wshock$cat_TS              # max wind > 17.5 m/s
data$w2 <- prep_data$wshock$cat_STS             # > 24.2 m/s
data$w3 <- prep_data$wshock$cat_TY              # > 32.5 m/s
data$w4 <- prep_data$wshock$cat_STY             # > 51 m/s
data$r1 <- prep_data$rshock$cat_moderate        # max 24h TC rain > 50 mm
data$r2 <- prep_data$rshock$cat_heavy           # > 100 mm
data$r3 <- prep_data$rshock$cat_intense         # > 200 mm
data$r4 <- prep_data$rshock$cat_torrential      # > 300 mm

# -- control: non-TC rainfall --------------------------------------------------
data$c1 <- prep_data$cshock$accum_ntc_AREA

# -- day of the storm in the month (item 3) ------------------------------------
# matched on ids, before any re-ordering of the rows
pw  <- read.csv(file.path(EST_IN, "panel_wind.csv"))
pr  <- read.csv(file.path(EST_IN, "panel_rain.csv"))
key <- paste(ids$region, ids$date)

key_of <- function(p) paste(p$region, sprintf("%04d-%02d-01", p$year, p$month))
iw <- match(key, key_of(pw))
ir <- match(key, key_of(pr))
stopifnot(!anyNA(iw), !anyNA(ir))

data$day_w  <- pw$peak_day[iw]
data$day_r  <- pr$day24[ir]
data$late_w <- as.integer(!is.na(data$day_w) & data$day_w > CUT)   # 1 = after day CUT
data$late_r <- as.integer(!is.na(data$day_r) & data$day_r > CUT)

# pooled upper categories and their late-month interaction
data$wu      <- data$w3 + data$w4              # TY or STY
data$ru      <- data$r3 + data$r4              # intense or torrential
data$wu_late <- data$wu * data$late_w
data$ru_late <- data$ru * data$late_r

# -- region, island, year, trend (item 4) --------------------------------------
island_of <- c(NCR = "Luzon", CAR = "Luzon", `Ilocos Region` = "Luzon", `Cagayan Valley` = "Luzon",
               `Central Luzon` = "Luzon", Calabarzon = "Luzon", Mimaropa = "Luzon", `Bicol Region` = "Luzon",
               `Western Visayas` = "Visayas", `Central Visayas` = "Visayas", `Eastern Visayas` = "Visayas",
               `Zamboanga Peninsula` = "Mindanao", `Northern Mindanao` = "Mindanao", `Davao Region` = "Mindanao",
               Soccsksargen = "Mindanao", Caraga = "Mindanao", ARMM = "Mindanao")
data$region <- ids$region
data$island <- unname(island_of[data$region])
data$year   <- as.integer(substr(ids$date, 1, 4))
data$trend  <- data$date_id
stopifnot(!anyNA(data$island))

# -- order by region and date, then shifted shocks, lags and leads -------------
setDT(data)
setorder(data, region_id, date_id)

shocks <- c("w1", "w2", "w3", "w4", "r1", "r2", "r3", "r4")

# shift: storms after day CUT are dated to the next month (w1s, ..., r4s)
for (s in shocks) {
  lt <- if (startsWith(s, "w")) "late_w" else "late_r"
  data[, paste0(s, "s") := pmax(get(s) * (1 - get(lt)),
                                data.table::shift(get(s) * get(lt), 1, fill = 0)), by = region_id]
}

lagged <- c(shocks, "c1", "wu", "ru", "wu_late", "ru_late", paste0(shocks, "s"))
for (v in lagged) for (l in 0:P)
  data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]
for (v in shocks) for (l in 1:FL)
  data[, paste0(v, "_f", l) := data.table::shift(get(v), -l), by = region_id]

# -- regressor names -----------------------------------------------------------
X  <- paste0(rep(shocks, each = P + 1), "_l", 0:P)    # shock lags  (w1_l0, ..., r4_l12)
C  <- paste0("c1_l", 0:P)                             # control lags
LD <- paste0(rep(shocks, each = FL), "_f", 1:FL)      # shock leads (w1_f1, ..., r4_f3)

shocks_p <- c("w1", "w2", "wu", "r1", "r2", "ru")
XP  <- paste0(rep(shocks_p, each = P + 1), "_l", 0:P)                          # pooled upper cats
XPL <- paste0(rep(c("wu_late", "ru_late"), each = P + 1), "_l", 0:P)           # late interactions
XS  <- paste0(rep(paste0(shocks, "s"), each = P + 1), "_l", 0:P)               # shifted

lab <- c(w1 = "TS", w2 = "STS", w3 = "TY", w4 = "STY",
         r1 = "Moderate", r2 = "Heavy", r3 = "Intense", r4 = "Torrential")

# ============================================================================
# 2. BASELINE REGRESSION (same as hdl_est.R, no leads)
# ----------------------------------------------------------------------------
# y = 12 lags of the 8 shocks + 12 lags of non-TC rain
#     | region + date + region x calendar month FE, Driscoll-Kraay SE
# ============================================================================
fml_base_y1 <- as.formula(paste("y1 ~", paste(c(X, C), collapse = " + "), "|", FE))
fml_base_y2 <- as.formula(paste("y2 ~", paste(c(X, C), collapse = " + "), "|", FE))

est_base_y1 <- feols(fml_base_y1, data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_base_y2 <- feols(fml_base_y2, data = data, panel.id = ~ region_id + date_id, vcov = "DK")

saveRDS(list(y1 = est_base_y1, y2 = est_base_y2), file.path(OUT_DIR, "est_baseline.RDS"))

sapply(c("w3", "w4", "r3", "r4"), function(s)
  100 * c(full = sum(coef(est_base_y1)[paste0(s, "_l", 0:2)])))


# ============================================================================
# 3. ITEM 1: LEADS
# ============================================================================

# -- baseline on the leads sample (leads lose the last FL months) --------------
est_base_sb_y1 <- feols(fml_base_y1, data = data, panel.id = ~ region_id + date_id,
                        subset = !is.na(data$w1_f3), vcov = "DK")
est_base_sb_y2 <- feols(fml_base_y2, data = data, panel.id = ~ region_id + date_id,
                        subset = !is.na(data$w1_f3), vcov = "DK")

etable(est_base_y2, est_base_sb_y2, keep = "w4_|r4_")
nobs(est_base_y2); nobs(est_base_sb_y2)
sapply(c("w3", "w4", "r3", "r4"), function(s)
  100 * c(full = sum(coef(est_base_y2)[paste0(s, "_l", 0:2)]),
          sub  = sum(coef(est_base_sb_y2)[paste0(s, "_l", 0:2)])))

# -- regression with leads -----------------------------------------------------
fml_lead_y1 <- as.formula(paste("y1 ~", paste(c(X, C, LD), collapse = " + "), "|", FE))
fml_lead_y2 <- as.formula(paste("y2 ~", paste(c(X, C, LD), collapse = " + "), "|", FE))
est_lead_y1 <- feols(fml_lead_y1, data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_lead_y2 <- feols(fml_lead_y2, data = data, panel.id = ~ region_id + date_id, vcov = "DK")

saveRDS(list(y1 = est_lead_y1, y2 = est_lead_y2), file.path(OUT_DIR, "est_leads.RDS"))

# -- lead coefficients and joint test per shock --------------------------------
coeftable(est_lead_y2)[LD, ]
for (s in shocks) {
  cat(s, ": ")
  print(wald(est_lead_y2, keep = paste0("^", s, "_f"), print = FALSE)$p)
}
coeftable(est_lead_y1)[LD, ]
for (s in shocks) {
  cat(s, ": ")
  print(wald(est_lead_y1, keep = paste0("^", s, "_f"), print = FALSE)$p)
}

# -- joint tests in a table ----------------------------------------------------
lead_tests <- do.call(rbind, lapply(c(y1 = "Headline", y2 = "Food"), function(o) {
  est <- if (o == "Headline") est_lead_y1 else est_lead_y2
  p   <- c(sapply(shocks, function(s) wald(est, keep = paste0("^", s, "_f"), print = FALSE)$p),
           all = wald(est, keep = "_f", print = FALSE)$p)
  data.frame(outcome = o, shock = names(p), wald_p = unname(p))
}))
# write.csv(lead_tests, file.path(OUT_DIR, "lead_tests.csv"), row.names = FALSE)

# ============================================================================
# 4. ITEM 2: ALTERNATIVE SEs
# ----------------------------------------------------------------------------
# DK with lags 3, 6, 12 always. Region-cluster CR1 and WCR (Webb weights)
# only if RUN_WCR; otherwise those columns are NA.
# ============================================================================
webb <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))

se_tab <- NULL
for (o in c("y1", "y2")) {
  est <- if (o == "y1") est_base_y1 else est_base_y2
  b   <- coef(est)
  
  # DK: same coefficients, other lags
  V_dk  <- vcov(est);              V_dk3  <- vcov(est, vcov = DK(3))
  V_dk6 <- vcov(est, vcov = DK(6)); V_dk12 <- vcov(est, vcov = DK(12))
  
  if (RUN_WCR) {
    # demeaned data (FWL: same coefficients as feols)
    dd <- data[obs(est)]
    fe <- dd[, .(region_id, date_id, rm = paste(region_id, month))]
    D  <- demean(as.matrix(dd[, c(o, X, C), with = FALSE]), f = fe)
    yt <- D[, 1]; Xt <- D[, -1]; g <- dd$region_id
    nG <- length(unique(g)); nN <- nrow(Xt); nK <- ncol(Xt)
    XtXi <- solve(crossprod(Xt))
    bt   <- drop(XtXi %*% crossprod(Xt, yt))
    stopifnot(max(abs(bt - b[colnames(Xt)])) < 1e-8)
    ut   <- yt - drop(Xt %*% bt)
    ssc  <- nG / (nG - 1) * (nN - 1) / (nN - nK)                       # CR1 factor
    XgX  <- lapply(split(seq_len(nN), g), function(i) crossprod(Xt[i, , drop = FALSE]))
    v    <- matrix(sample(webb, nG * B_WCR, replace = TRUE), nG, B_WCR) # Webb weight per region x draw
  }
  
  for (s in shocks) for (h in 0:12) {
    r   <- as.numeric(names(b) %in% paste0(s, "_l", 0:h))
    ce  <- sum(r * b)
    sev <- function(V) sqrt(drop(r %*% V %*% r))
    se_cr1 <- p_cr1 <- p_wcr <- NA
    
    if (RUN_WCR) {
      # region cluster (CR1)
      a      <- drop(XtXi %*% r)
      se_cr1 <- sqrt(ssc * sum(drop(rowsum(Xt * ut, g) %*% a)^2))
      t_obs  <- ce / se_cr1
      p_cr1  <- 2 * pt(-abs(t_obs), df = nG - 1)
      
      # WCR: impose r'b = 0, resample restricted residuals by region
      bR  <- bt - a * ce / sum(r * a)
      SR  <- rowsum(Xt * (yt - drop(Xt %*% bR)), g)
      M   <- t(sapply(XgX, function(m) drop(a %*% m)))
      db  <- XtXi %*% crossprod(SR, v)                        # b* - bR, K x B
      sc  <- drop(SR %*% a) * v - M %*% db                    # bootstrap cluster scores, G x B
      t_b <- drop(r %*% db) / sqrt(ssc * colSums(sc^2))
      p_wcr <- mean(abs(t_b) >= abs(t_obs))
    }
    
    se_tab <- rbind(se_tab, data.frame(
      outcome = o, shock = s, h = h, est = ce,
      se_dk = sev(V_dk), se_dk3 = sev(V_dk3), se_dk6 = sev(V_dk6), se_dk12 = sev(V_dk12),
      se_cr1 = se_cr1, p_cr1 = p_cr1, p_wcr = p_wcr))
  }
}
print(se_tab, digits = 3)

# -- figures -------------------------------------------------------------------
OUT  <- "y2"                                   # "y2" food, "y1" headline
NAME <- c(y1 = "headline", y2 = "food")[[OUT]]
st <- se_tab[se_tab$outcome == OUT, ]
st$panel <- factor(lab[st$shock], levels = lab)

# Figure 1: 95% bands under DK with different lags (same point estimate)
d1 <- rbind(
  data.frame(st[, c("panel", "h", "est")], lag = "DK (default)", se = st$se_dk),
  data.frame(st[, c("panel", "h", "est")], lag = "DK, lag 3",    se = st$se_dk3),
  data.frame(st[, c("panel", "h", "est")], lag = "DK, lag 6",    se = st$se_dk6),
  data.frame(st[, c("panel", "h", "est")], lag = "DK, lag 12",   se = st$se_dk12))
d1$lag <- factor(d1$lag, levels = c("DK (default)", "DK, lag 3", "DK, lag 6", "DK, lag 12"))

p1 <- ggplot(d1, aes(h)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(aes(y = 100 * (est - 1.96 * se), colour = lag)) +
  geom_line(aes(y = 100 * (est + 1.96 * se), colour = lag)) +
  geom_line(aes(y = 100 * est), linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 4, scales = "free_y") +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  labs(x = "Months after shock", y = paste0("Cumulative effect on ", NAME, " prices (%)"),
       colour = "95% band") +
  theme_minimal() + theme(legend.position = "bottom")
print(p1)

# Figure 2: p-values by horizon, DK (baseline) vs WCR by region
if (RUN_WCR) {
  d2 <- rbind(
    data.frame(st[, c("panel", "h")], method = "DK (baseline)",
               p = 2 * pnorm(-abs(st$est / st$se_dk))),
    data.frame(st[, c("panel", "h")], method = "WCR, cluster region",
               p = st$p_wcr))
  d2$p <- pmax(d2$p, 1e-4)   # floor: WCR can't go below 1/B; tiny DK p-values squash the axis
  
  p2 <- ggplot(d2, aes(h, p, colour = method)) +
    geom_hline(yintercept = c(0.05, 0.10), linetype = "dashed", colour = "grey50") +
    geom_line() + geom_point(size = 1) +
    facet_wrap(~ panel, ncol = 4) +
    scale_y_log10(breaks = c(1e-4, 0.001, 0.01, 0.05, 0.1, 0.5, 1),
                  labels = c("<0.0001", "0.001", "0.01", "0.05", "0.1", "0.5", "1")) +
    scale_x_continuous(breaks = seq(0, 12, 3)) +
    labs(x = "Months after shock", y = paste0("p-value, ", NAME, " (log scale)"), colour = NULL) +
    theme_minimal() + theme(legend.position = "bottom")
  print(p2)
}
# Check fwildclusterboot later

# ============================================================================
# 5. ITEM 3: STORM DAY IN THE MONTH (food)
# ============================================================================
est_pool_y2  <- feols(as.formula(paste("y2 ~", paste(c(XP, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_plate_y2 <- feols(as.formula(paste("y2 ~", paste(c(XP, XPL, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_shift_y2 <- feols(as.formula(paste("y2 ~", paste(c(XS, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")

# -- cumulative effect of a set of regressor families, h = 0..12, with SE ------
# vars = "wu" -> sum of wu lags; vars = c("wu", "wu_late") -> late storms
cum_path <- function(est, vars, H = 12) {
  b <- coef(est); V <- vcov(est)
  do.call(rbind, lapply(0:H, function(h) {
    r <- as.numeric(names(b) %in% paste0(rep(vars, each = h + 1), "_l", 0:h))
    data.frame(h = h, est = 100 * sum(r * b), se = 100 * sqrt(drop(r %*% V %*% r)))
  }))
}

# -- table: cumulative effect (SE) at h = 0, 1, 3, 6, 12 -----------------------
HS <- c(0, 1, 3, 6, 12)
cell <- function(d) sprintf("%.2f (%.2f)", d$est[d$h %in% HS], d$se[d$h %in% HS])
tab <- rbind(
  `TY, baseline`             = cell(cum_path(est_base_y2,  "w3")),
  `STY, baseline`            = cell(cum_path(est_base_y2,  "w4")),
  `Upper wind, pooled`       = cell(cum_path(est_pool_y2,  "wu")),
  `Upper wind, early`        = cell(cum_path(est_plate_y2, "wu")),
  `Upper wind, late`         = cell(cum_path(est_plate_y2, c("wu", "wu_late"))),
  `Upper wind, late - early` = cell(cum_path(est_plate_y2, "wu_late")),
  `TY, shifted`              = cell(cum_path(est_shift_y2, "w3s")),
  `STY, shifted`             = cell(cum_path(est_shift_y2, "w4s")),
  `Intense, baseline`        = cell(cum_path(est_base_y2,  "r3")),
  `Torrential, baseline`     = cell(cum_path(est_base_y2,  "r4")),
  `Upper rain, pooled`       = cell(cum_path(est_pool_y2,  "ru")),
  `Upper rain, early`        = cell(cum_path(est_plate_y2, "ru")),
  `Upper rain, late`         = cell(cum_path(est_plate_y2, c("ru", "ru_late"))),
  `Upper rain, late - early` = cell(cum_path(est_plate_y2, "ru_late")),
  `Intense, shifted`         = cell(cum_path(est_shift_y2, "r3s")),
  `Torrential, shifted`      = cell(cum_path(est_shift_y2, "r4s")))
colnames(tab) <- paste0("h=", HS)
print(noquote(tab))

# -- Figure A: pooled upper categories, pooled vs early vs late -----------------
dA <- rbind(
  data.frame(family = "Upper wind (TY + STY)",             model = "Pooled",             cum_path(est_pool_y2,  "wu")),
  data.frame(family = "Upper wind (TY + STY)",             model = "Early (day <= CUT)", cum_path(est_plate_y2, "wu")),
  data.frame(family = "Upper wind (TY + STY)",             model = "Late (day > CUT)",   cum_path(est_plate_y2, c("wu", "wu_late"))),
  data.frame(family = "Upper rain (intense + torrential)", model = "Pooled",             cum_path(est_pool_y2,  "ru")),
  data.frame(family = "Upper rain (intense + torrential)", model = "Early (day <= CUT)", cum_path(est_plate_y2, "ru")),
  data.frame(family = "Upper rain (intense + torrential)", model = "Late (day > CUT)",   cum_path(est_plate_y2, c("ru", "ru_late"))))
dA$model  <- factor(dA$model, levels = c("Pooled", "Early (day <= CUT)", "Late (day > CUT)"))
dA$family <- factor(dA$family, levels = unique(dA$family))

pA <- ggplot(dA, aes(h, est, colour = model, fill = model)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ family, scales = "free_y") +
  scale_colour_manual(values = c("black", "#1F78B4", "#E66101")) +
  scale_fill_manual(values = c("black", "#1F78B4", "#E66101")) +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  labs(x = "Months after shock", y = "Cumulative effect on food prices (%)", colour = NULL, fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
print(pA)

# -- Figure B: shift vs baseline, 4 upper categories ---------------------------
up <- c(w3 = "TY", w4 = "STY", r3 = "Intense", r4 = "Torrential")
dB <- do.call(rbind, lapply(names(up), function(s) rbind(
  data.frame(panel = up[[s]], model = "Baseline",                   cum_path(est_base_y2,  s)),
  data.frame(panel = up[[s]], model = "Late storms moved to t + 1", cum_path(est_shift_y2, paste0(s, "s"))))))
dB$panel <- factor(dB$panel, levels = up)

pB <- ggplot(dB, aes(h, est, colour = model, fill = model)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = c("black", "#7B3294")) +
  scale_fill_manual(values = c("black", "#7B3294")) +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  labs(x = "Months after shock", y = "Cumulative effect on food prices (%)", colour = NULL, fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
print(pB)

# ============================================================================
# 6. ITEM 4: FIXED-EFFECT STRUCTURE (food)
# ============================================================================

# -- models: combinations of the baseline blocks, then extensions --------------
# region x month contains region, so "region + region x month" = "region x month".
FE_SET <- c(`None`                             = "",
            `Region`                           = "region_id",
            `Date`                             = "date_id",
            `Region x month`                   = "region_id^month",
            `Region + date`                    = "region_id + date_id",
            `Region x month + date (baseline)` = FE,
            `Baseline + region trends`         = paste(FE, "+ region_id[trend]"),
            `Baseline + region x year`         = paste(FE, "+ region_id^year"),
            `Island x date`                    = "region_id + island^date_id + region_id^month")

rhs <- paste(c(X, C), collapse = " + ")
est_fe <- lapply(FE_SET, function(fe) {
  fml <- if (fe == "") paste("y2 ~", rhs) else paste("y2 ~", rhs, "|", fe)
  feols(as.formula(fml), data = data, panel.id = ~ region_id + date_id, vcov = "DK")
})

# -- cumulative effects with stars at h = 1, 3, 6 ------------------------------
CATS <- c(TY = "w3", STY = "w4", Intense = "r3", Torrential = "r4")
H_FE <- c(1, 3, 6)

cum_tab <- function(est, s, h) {
  b  <- coef(est); r <- as.numeric(names(b) %in% paste0(s, "_l", 0:h))
  bh <- sum(r * b); seh <- sqrt(drop(r %*% vcov(est) %*% r))
  p  <- 2 * pt(-abs(bh / seh), df = degrees_freedom(est, "t"))
  data.frame(b = 100 * bh, se = 100 * seh, p = p)
}

fe_long <- do.call(rbind, lapply(names(est_fe), function(m)
  do.call(rbind, lapply(names(CATS), function(k)
    do.call(rbind, lapply(H_FE, function(h)
      cbind(model = m, cat = k, h = h, cum_tab(est_fe[[m]], CATS[k], h))))))))

fe_long$stars <- as.character(cut(fe_long$p, c(-Inf, .01, .05, .10, Inf),
                                  c("***", "**", "*", "")))
fe_long$cell  <- sprintf("%.2f%s (%.2f)", fe_long$b, fe_long$stars, fe_long$se)
fe_long$cat   <- factor(fe_long$cat, levels = names(CATS))

# -- table (console) -----------------------------------------------------------
for (h in H_FE) {
  cat("\nh =", h, "\n")
  d <- fe_long[fe_long$h == h, ]
  print(noquote(tapply(d$cell, list(factor(d$model, levels = names(est_fe)), d$cat), identity)))
}

# ============================================================================
# 7. ITEM 6: SUM vs MAX OF EVENTS (food)
# ============================================================================

# -- storm counts per class (item 6) -------------------------------------------
key_d <- paste(data$region, sprintf("%04d-%02d-01", data$year, data$month))   # rows as sorted now
idx_w <- match(key_d, key_of(pw))
data$n1 <- pw$n_TS[idx_w]
data$n2 <- pw$n_STS[idx_w]
data$n3 <- pw$n_TY[idx_w]
data$n4 <- pw$n_STY[idx_w]
stopifnot(!anyNA(data$n1))
# check: the worst-category dummies are recovered from the counts
stopifnot(all(data$w4 == (data$n4 > 0)),
          all(data$w3 == (data$n3 > 0 & data$n4 == 0)))

XN <- c(paste0(rep(c("n1", "n2", "n3", "n4"), each = P + 1), "_l", 0:P),   # wind counts
        paste0(rep(c("r1", "r2", "r3", "r4"), each = P + 1), "_l", 0:P))   # rain as baseline

for (v in c("n1", "n2", "n3", "n4")) for (l in 0:P)
  data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]

est_sum_y2 <- feols(as.formula(paste("y2 ~", paste(c(XN, C), collapse = " + "), "|", FE)),
                    data = data, panel.id = ~ region_id + date_id, vcov = "DK")

stars <- function(p) as.character(cut(p, c(-Inf, .01, .05, .10, Inf), c("***", "**", "*", "")))
cell6 <- function(est, s, h) { d <- cum_tab(est, s, h)
sprintf("%.2f%s (%.2f)", d$b, stars(d$p), d$se) }

H6 <- c(1, 3, 6)
rows6 <- list(`TS, max (baseline)`  = list(est_base_y2, "w1"), `TS, sum (count)`  = list(est_sum_y2, "n1"),
              `STS, max (baseline)` = list(est_base_y2, "w2"), `STS, sum (count)` = list(est_sum_y2, "n2"),
              `TY, max (baseline)`  = list(est_base_y2, "w3"), `TY, sum (count)`  = list(est_sum_y2, "n3"),
              `STY, max (baseline)` = list(est_base_y2, "w4"), `STY, sum (count)` = list(est_sum_y2, "n4"),
              `Intense, baseline`    = list(est_base_y2, "r3"), `Intense, sum model`    = list(est_sum_y2, "r3"),
              `Torrential, baseline` = list(est_base_y2, "r4"), `Torrential, sum model` = list(est_sum_y2, "r4"))
tab6 <- t(sapply(rows6, function(x) sapply(H6, function(h) cell6(x[[1]], x[[2]], h))))
colnames(tab6) <- paste0("h=", H6)
print(noquote(tab6))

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
key_d <- paste(data$region, sprintf("%04d-%02d-01", data$year, data$month))   # rows as sorted now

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

lagn <- function(v) paste0(rep(v, each = P + 1), "_l", 0:P)
est_strict <- lapply(P_SETS, function(v)
  feols(as.formula(paste("y2 ~", paste(c(lagn(v), C), collapse = " + "), "|", FE)),
        data = data, panel.id = ~ region_id + date_id, vcov = "DK"))

# -- table: pooled upper classes at h = 1, 3, 6 ----------------------------------
stars  <- function(p) as.character(cut(p, c(-Inf, .01, .05, .10, Inf), c("***", "**", "*", "")))
cell_s <- function(est, s, h) { d <- cum_tab(est, s, h); sprintf("%.2f%s (%.2f)", d$b, stars(d$p), d$se) }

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

cum_diff <- function(est, s1, s2, h) {       # cumulative s1 - s2, with stars
  b <- coef(est); r <- as.numeric(names(b) %in% paste0(s1, "_l", 0:h)) -
    as.numeric(names(b) %in% paste0(s2, "_l", 0:h))
  bh <- sum(r * b); seh <- sqrt(drop(r %*% vcov(est) %*% r))
  p  <- 2 * pt(-abs(bh / seh), df = degrees_freedom(est, "t"))
  sprintf("%.2f%s (%.2f)", 100 * bh, stars(p), 100 * seh)
}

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

# ============================================================================
# 11. ITEM 8: SIMULTANEOUS (SUP-t) CONFIDENCE BANDS for the cumulative IRF (food)
# ----------------------------------------------------------------------------
# Montiel Olea and Plagborg-Moller (2019, J. Applied Econometrics 34(1), 1-17).
# Pointwise 95% bands cover each horizon separately; the sup-t band covers the
# whole path h = 0..12 jointly with 95% probability. Critical value: the 95%
# quantile of max_h |Z_h / sd_h|, Z ~ N(0, Sigma), Sigma = vcov of the path.
# ============================================================================
B_SUPT <- 100000
set.seed(20261210)

supt_path <- function(est, s, H = 12, level = 0.95) {
  b <- coef(est); V <- vcov(est)
  R <- t(sapply(0:H, function(h) as.numeric(names(b) %in% paste0(s, "_l", 0:h))))  # (H+1) x K
  theta <- drop(R %*% b)
  Sig   <- R %*% V %*% t(R)
  sdv   <- sqrt(diag(Sig))
  L     <- chol(Sig + diag(1e-14, nrow(Sig)))                                      # Sig = L'L
  Z     <- matrix(rnorm(B_SUPT * nrow(Sig)), B_SUPT) %*% L                         # draws ~ N(0, Sig)
  crit  <- unname(quantile(apply(abs(sweep(Z, 2, sdv, "/")), 1, max), level))
  data.frame(h = 0:H, est = 100 * theta, se = 100 * sdv, crit = crit)
}

up <- c(w3 = "TY", w4 = "STY", r3 = "Intense", r4 = "Torrential")
dT <- do.call(rbind, lapply(names(up), function(s)
  data.frame(panel = up[[s]], supt_path(est_base_y2, s))))
dT$panel <- factor(dT$panel, levels = up)

# critical values (pointwise is 1.96)
round(tapply(dT$crit, dT$panel, unique), 2)

# table: pointwise vs sup-t 95% intervals at h = 1, 3, 6, 12
HT <- c(1, 3, 6, 12)
d <- dT[dT$h %in% HT, ]
print(noquote(data.frame(panel = d$panel, h = d$h, est = sprintf("%.2f", d$est),
                         pointwise = sprintf("[%.2f, %.2f]", d$est - 1.96 * d$se,   d$est + 1.96 * d$se),
                         sup_t     = sprintf("[%.2f, %.2f]", d$est - d$crit * d$se, d$est + d$crit * d$se))))

# figure: pointwise (dark) and sup-t (light) bands
pT <- ggplot(dT, aes(h, est)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = est - crit * se, ymax = est + crit * se), fill = "#1F78B4", alpha = 0.15) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), fill = "#1F78B4", alpha = 0.30) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 4, scales = "free_y") +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  labs(x = "Months after shock", y = "Cumulative effect on food prices (%)",
       caption = "Dark: pointwise 95%. Light: sup-t 95% simultaneous band.") +
  theme_minimal()
print(pT)


# ============================================================================
# 12. ITEM 5: RAIN RADIUS (food)
# ----------------------------------------------------------------------------
# TC rain attributed within RADII km instead of 500 km. Both the rain dummies
# AND the non-TC rain control change with the radius (non-TC = total - TC rain).
# Panels from alt_measures/alt_rain_radius.R: est_inputs/alt/rain_r<R>/.
# Wind is unchanged. Columns: r1_<R>..r4_<R>, c1_<R>.
# ============================================================================
RADII <- c(300, 700)

for (R in RADII) {
  f_r <- file.path(EST_IN, "alt", paste0("rain_r", R))
  prr <- read.csv(file.path(f_r, "panel_rain.csv"))
  ctr <- readRDS(file.path(f_r, "panel_control.RDS"))$total_rain
  i_r <- match(key_d, key_of(prr)); i_c <- match(key_d, key_of(ctr))
  stopifnot(!anyNA(i_r), !anyNA(i_c))
  data[[paste0("r1_", R)]] <- prr$cat_moderate[i_r]
  data[[paste0("r2_", R)]] <- prr$cat_heavy[i_r]
  data[[paste0("r3_", R)]] <- prr$cat_intense[i_r]
  data[[paste0("r4_", R)]] <- prr$cat_torrential[i_r]
  data[[paste0("c1_", R)]] <- ctr$accum_ntc_AREA[i_c]
  for (v in paste0(c("r1_", "r2_", "r3_", "r4_", "c1_"), R)) for (l in 0:P)
    data[, paste0(v, "_l", l) := data.table::shift(get(v), l), by = region_id]
}

# how many region-months per rain class, by radius (baseline = 500 km)
sapply(c(`500` = "", setNames(paste0("_", RADII), RADII)), function(sfx)
  sapply(c("r1", "r2", "r3", "r4"), function(r) sum(data[[paste0(r, sfx)]], na.rm = TRUE)))

# -- models: baseline (500 km) and each radius -----------------------------------
est_rad <- c(list(`500 km (baseline)` = est_base_y2),
             setNames(lapply(RADII, function(R) {
               xr <- c(lagn(c("w1", "w2", "w3", "w4")),
                       lagn(paste0(c("r1_", "r2_", "r3_", "r4_"), R)))
               cr <- paste0("c1_", R, "_l", 0:P)
               feols(as.formula(paste("y2 ~", paste(c(xr, cr), collapse = " + "), "|", FE)),
                     data = data, panel.id = ~ region_id + date_id, vcov = "DK")
             }), paste(RADII, "km")))

# -- table: upper categories at h = 1, 3, 6 ---------------------------------------
sfx_of <- c("", paste0("_", RADII))                       # regressor suffix per model
tab_rad <- do.call(rbind, lapply(c(TY = "w3", STY = "w4", Intense = "r3", Torrential = "r4"), function(s)
  t(sapply(seq_along(est_rad), function(j) {
    v <- if (startsWith(s, "r")) paste0(s, sfx_of[j]) else s
    sapply(H_ALT, function(h) cell_s(est_rad[[j]], v, h))
  }))))
rownames(tab_rad) <- paste(rep(c("TY", "STY", "Intense", "Torrential"), each = length(est_rad)),
                           names(est_rad), sep = ", ")
colnames(tab_rad) <- paste0("h=", H_ALT)
print(noquote(tab_rad))

L_SHOW <- 0:4
rn <- c("r1", "r2", "r3", "r4"); wn <- c("w3", "w4")
dict_rad <- c(
  setNames(rep(paste0(rep(rn, each = length(L_SHOW)), " L", L_SHOW), 3),
           c(outer(paste0(rep(rn, each = length(L_SHOW)), "_l", L_SHOW), "", paste0),
             paste0(rep(rn, each = length(L_SHOW)), "_300_l", L_SHOW),
             paste0(rep(rn, each = length(L_SHOW)), "_700_l", L_SHOW))),
  setNames(paste0(rep(wn, each = length(L_SHOW)), " L", L_SHOW),
           paste0(rep(wn, each = length(L_SHOW)), "_l", L_SHOW)))

etable(est_rad, dict = dict_rad,
       keep = "%^(r[1-4]|w[34])(_300|_700)?_l[0-4]$",
       digits = 3, signif.code = c("***" = 0.01, "**" = 0.05, "*" = 0.10))
