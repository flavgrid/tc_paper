# ============================================================================
# 07_supt.R : item 8, simultaneous (sup-t) bands for the cumulative IRF (food)
# ----------------------------------------------------------------------------
#   Montiel Olea and Plagborg-Moller (2019)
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
