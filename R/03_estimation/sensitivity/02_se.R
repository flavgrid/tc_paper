# ============================================================================
# 02_se.R : item 2, alternative standard errors
# ----------------------------------------------------------------------------
#   DK with lags 3 / 6 / 12; region cluster CR1 and WCR bootstrap if RUN_WCR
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
# 0. OPTIONS
# ============================================================================
RUN_WCR <- FALSE                      # TRUE: wild cluster restricted bootstrap (slow)
B_WCR   <- 9999                       # bootstrap draws
set.seed(20261210)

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
