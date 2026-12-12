# ============================================================================
# 03_timing.R : item 3, storm day in the month (food)
# ----------------------------------------------------------------------------
#   pooled upper classes, early vs late storms, late storms shifted to t + 1
# Needs sens_data.RDS from 00_data_baseline.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/sensitivity/fn-&-sens.R"))
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")
list2env(readRDS(file.path(OUT_DIR, "sens_data.RDS")), envir = globalenv())

# ============================================================================
# 5. ITEM 3: STORM DAY IN THE MONTH (food)
# ============================================================================
est_pool_y2  <- feols(as.formula(paste("y2 ~", paste(c(XP, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_plate_y2 <- feols(as.formula(paste("y2 ~", paste(c(XP, XPL, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_shift_y2 <- feols(as.formula(paste("y2 ~", paste(c(XS, C), collapse = " + "), "|", FE)),
                      data = data, panel.id = ~ region_id + date_id, vcov = "DK")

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
