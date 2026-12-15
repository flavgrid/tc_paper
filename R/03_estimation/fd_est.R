# ============================================================================
# fd_est.R : food CPI (01.1), fixest distributed-lag engine
# ----------------------------------------------------------------------------
#   1. data (A_setup.R with SELECT_DATA = 2: food + its 9 subgroups,
#      weights as given in est_inputs/weights_food.csv)
#   2. baseline DL regression on food inflation
#   3. exact contribution decomposition by food subgroup
#        -> figest_contribf2.pdf   (appendix)
#        -> fd_irf_rustic.pdf      cumulative food IRFs, 2x4
#   4. event decomposition (which storms carry each cumulative effect)
#        -> contrib_ev.pdf         (appendix)
#        -> output/estimation/fd_event_*.csv
#   5. saves the objects used by event_checks.R
#
# Previously Z_fd_est.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-fixest.R"))
source(file.path(CODE_DIR, "03_estimation/irf_styles.R"))
OUT_DIR <- OUT_EST                                     # used by A_setup.R

# ============================================================================
# 1. DATA
# ============================================================================
SELECT_DATA <- 2
FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R
P  <- 12
H  <- 3                               # horizon of the event decomposition

source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
prep_data <- readRDS(file.path(OUT_EST, "list_df.RDS"))

dep <- data.frame(y1 = prep_data[["depvar"]][, "cat_food_0"])     # food log-change
wdp <- prep_data[["depvar"]][, -1] * prep_data[["effwgt"]]         # 9 subgroup contributions
colnames(wdp) <- paste0("yw", 1:9)
yk <- colnames(wdp)

data <- build_dl_data(prep_data, dep, wdp, P = P)
X <- dl_X(P); C <- dl_C(P)

# ============================================================================
# 2. BASELINE REGRESSION
# ============================================================================
est <- feols(mk("y1"), data = data, panel.id = ~ region_id + date_id, vcov = "DK")
cum_all <- cum_all_shocks(est)

# ============================================================================
# 3. CONTRIBUTION DECOMPOSITION BY SUBGROUP
# ============================================================================
est_k <- feols(mk(paste0("c(", paste(yk, collapse = ", "), ")")), data = data,
               panel.id = ~ region_id + date_id, vcov = "DK")
data$yres <- data$y1 - rowSums(as.data.frame(data)[, yk])
est_r <- feols(mk("yres"), data = data, panel.id = ~ region_id + date_id, vcov = "DK")

gap <- max(abs(coef(est) - (Reduce(`+`, lapply(seq_along(est_k), function(k) coef(est_k[[k]]))) + coef(est_r))))
cat("Adding-up gap (should be ~1e-15):", gap, "\n")

cum_coeff <- contrib_table(est, est_k, est_r, yk)

# yw1..yw9 = cat_food_1..9
groups <- list(Cereals          = "yw1",
               Meat             = "yw2",
               `Fish & seafood` = "yw3",
               Fruits           = "yw6",
               Vegetables       = "yw7",
               `Other food`     = c("yw4", "yw5", "yw8", "yw9"),  # dairy, oils, sugar, n.e.c.
               Residual         = "yres")
pal <- c(Cereals = "#D9C27E", Meat = "#A65D57", `Fish & seafood` = "#4F7CA8",
         Fruits = "#E08A2E", Vegetables = "#5A8F3E", `Other food` = "grey70",
         Residual = "grey90")
shock_lab <- c(w3 = "Typhoon", w4 = "Super typhoon",
               r3 = "Intense rainfall", r4 = "Torrential rainfall")

keep <- function(d) { d <- d[d$shock %in% names(shock_lab), ]
  d$panel <- factor(shock_lab[d$shock], levels = shock_lab); d }
bars <- do.call(rbind, lapply(names(groups), function(g)
  data.frame(shock = cum_coeff$treatments, h = cum_coeff$horizon, part = g,
             value = 100 * rowSums(cum_coeff[, groups[[g]], drop = FALSE]))))
bars <- keep(bars); bars$part <- factor(bars$part, levels = names(groups))
tot  <- keep(transform(cum_all, value = 100 * est, lo = 100 * (est - 1.96 * se),
                       hi = 100 * (est + 1.96 * se)))

p_contrib <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_ribbon(data = tot, aes(h, ymin = lo, ymax = hi), fill = "grey55", alpha = 0.18) +
  geom_col(data = bars, aes(h, value, fill = part), width = 0.72) +
  geom_line(data = tot, aes(h, value, linetype = "Food (total)"), colour = "grey10", linewidth = 0.6) +
  geom_point(data = tot, aes(h, value), colour = "grey10", size = 0.9) +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_linetype_manual(values = c(`Food (total)` = "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Months after shock", y = "Cumulative effect (%) and contributions (pp)") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, order = 1),
         linetype = guide_legend(order = 2)) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.box = "vertical",
        panel.grid.minor = element_blank(), strip.text = element_text(size = 12),
        legend.text = element_text(size = 10), axis.title = element_text(size = 11))
save_fig(p_contrib, "figest_contribf2.pdf", width = 7, height = 6)

# cumulative food IRFs, same style as the headline figure
p_rustic <- plot_irf_grid(irf_data(est, cum_effect), "rustic",
                          ylab = "Cumulative effect on food prices (%)",
                          axis_title_size = 20, strip_size = 20, axis_text_size = 18, grid = TRUE)
save_fig(p_rustic, "fd_irf_rustic.pdf", width = 10, height = 5.2)

# ============================================================================
# 4. EVENT DECOMPOSITION (Goulet Coulombe - Klieber style)
# ----------------------------------------------------------------------------
# beta = sum_i W_i * y-tilde_i, with W = X_raw (X~'X~)^-1 and y-tilde = M_Z y
# (Z = fixed effects + controls). Only rows with an active shock carry weight.
# ============================================================================
dd <- data[complete.cases(data[, c("y1", X, C), with = FALSE])]
stopifnot(nrow(dd) == nobs(est))
dlab <- unique(data.frame(date_id = prep_data$ids_df$date_id, date = as.Date(prep_data$ids_df$date)))

fe <- dd[, .(region_id, date_id, rm = paste(region_id, month))]
D  <- demean(as.matrix(dd[, c("y1", X, C), with = FALSE]), f = fe)
Ct <- D[, C]
resid_C <- function(A) A - Ct %*% solve(crossprod(Ct), crossprod(Ct, A))
yt   <- drop(resid_C(D[, "y1", drop = FALSE]))       # y-tilde
Xt   <- resid_C(D[, X])                              # shocks, residualized
Xraw <- as.matrix(dd[, X, with = FALSE])
W    <- Xraw %*% solve(crossprod(Xt))
colnames(W) <- X

# check: the weights reproduce the coefficients
cat("Event weights reproduce coefficients, max gap:", max(abs(colSums(W * yt) - coef(est)[X])), "\n")

decomp_event <- function(shock, H, W, yt, Xraw, dd, b, dlab) {
  CE <- sum(b[paste0(shock, "_l", 0:H)])
  own <- NULL; other <- 0
  for (l in 0:H) {
    k    <- paste0(shock, "_l", l)
    term <- W[, k] * yt
    act  <- Xraw[, k] == 1
    if (any(act)) own <- rbind(own, data.frame(region_id = dd$region_id[act],
                                               event_date = dd$date_id[act] - l,
                                               lag = l, value = term[act]))
    other <- other + sum(term[!act])
  }
  ev <- aggregate(value ~ event_date, own, sum)
  ev <- merge(ev, dlab, by.x = "event_date", by.y = "date_id")
  ev$n_regions <- sapply(ev$event_date, function(t) length(unique(own$region_id[own$event_date == t])))
  ev <- ev[order(-abs(ev$value)), ]
  ev$share     <- ev$value / CE
  ev$share_abs <- abs(ev$value) / sum(abs(ev$value))
  ev$shock <- shock; ev$H <- H
  list(ev = ev, own = own, other = other, CE = CE,
       check = CE - sum(own$value) - other,
       conc = c(n_event_dates = nrow(ev), top1 = ev$share_abs[1],
                top5 = sum(head(ev$share_abs, 5)), effective_n = 1 / sum(ev$share_abs^2)))
}

res <- lapply(c(w3 = "w3", w4 = "w4", r3 = "r3", r4 = "r4"), decomp_event,
              H = H, W = W, yt = yt, Xraw = Xraw, dd = dd, b = coef(est), dlab = dlab)
stopifnot(all(abs(sapply(res, function(r) r$check)) < 1e-8))   # events + other rows = CE

conc <- round(t(sapply(res, function(r) c(CE = 100 * r$CE, r$conc))), 3)
print(conc)
write.csv(conc, file.path(OUT_EST, "fd_event_concentration.csv"))
ev_all <- do.call(rbind, lapply(res, function(r) r$ev))
write.csv(ev_all, file.path(OUT_EST, "fd_event_contributions.csv"), row.names = FALSE)

# -- contrib_ev: contribution of each event date, by shock ---------------------
shock_col <- c(Typhoon = "#E08A2E", `Super typhoon` = "#B03A2E",
               `Intense rainfall` = "#6C9BD2", `Torrential rainfall` = "#2E5C8A")
ev_all$cat <- factor(shock_lab[ev_all$shock], levels = shock_lab)
top <- do.call(rbind, lapply(split(ev_all, ev_all$cat), function(d) head(d, 3)))
top$lab <- format(top$date, "%b %Y")

p_ev <- ggplot(ev_all, aes(date, 100 * value, colour = cat)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_segment(aes(xend = date, y = 0, yend = 100 * value), linewidth = 0.7) +
  geom_point(aes(size = n_regions)) +
  ggrepel::geom_text_repel(data = top, aes(label = lab), vjust = -0.9, size = 2.6, colour = "grey20") +
  facet_grid(cat ~ ., scales = "free_y") +
  scale_colour_manual(values = shock_col, guide = "none") +
  scale_size_continuous(range = c(1.2, 3.5), name = "Regions hit") +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.3))) +
  labs(x = NULL, y = "Contribution (pp)") +
  theme_minimal(base_size = 10) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
        panel.grid.minor = element_blank(), legend.position = "bottom")
save_fig(p_ev, "contrib_ev.pdf", width = 8, height = 6)

# ============================================================================
# 5. OBJECTS FOR event_checks.R
# ============================================================================
saveRDS(list(data = data, dd = dd, X = X, C = C, P = P, est = est, W = W, yt = yt,
             Xraw = Xraw, fe = fe, dlab = dlab, ids_df = prep_data$ids_df),
        file.path(OUT_EST, "fd_event_objects.RDS"))
cat("fd_est.R done.\n")
