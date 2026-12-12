# ============================================================================
# 04_fe.R : item 4, fixed-effect structure (food)
# ----------------------------------------------------------------------------
#   combinations of the baseline FE blocks, region trends, region x year, island x date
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
