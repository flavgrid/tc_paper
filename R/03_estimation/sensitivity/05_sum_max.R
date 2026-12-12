# ============================================================================
# 05_sum_max.R : item 6, sum vs max of events (food)
# ----------------------------------------------------------------------------
#   wind dummies replaced by storm counts per class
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
# 7. ITEM 6: SUM vs MAX OF EVENTS (food)
# ============================================================================

# -- storm counts per class (item 6) -------------------------------------------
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
