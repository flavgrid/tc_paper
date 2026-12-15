# ============================================================================
# hdl_est.R : headline CPI, fixest distributed-lag engine
# ----------------------------------------------------------------------------
#   1. data (A_setup.R with SELECT_DATA = 1: headline + 12 COICOP divisions)
#   2. baseline DL regression, headline (y1) and food & non-alc. beverages (y2)
#   3. exact contribution decomposition of the headline response by division
#   4. paper figures:
#        irf_rustic.pdf       cumulative headline IRFs, 2x4        (main text)
#        IC_ov.pdf            ladder at h = 3, food vs headline     (appendix)
#        hdl_contrib_food_nonfood.pdf  headline = food + non-food + residual
#        figest_contrib.pdf   headline split by all 12 divisions   (online appendix)
#   5. food signed share of the headline response (csv)
#
# Previously Z_hdl_est.R. Run from the repository root.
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
SELECT_DATA <- 1                      # 1 = headline + divisions, 2 = food + subgroups
FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R
P  <- 12                              # lags 0..P
H  <- 3                               # horizon for the single-horizon figures

source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())
prep_data <- readRDS(file.path(OUT_EST, "list_df.RDS"))

# dependent variables: column 1 = cat_0 (headline), column 2 = cat_1
# (food & non-alc. beverages; cat_1_1 is dropped in A_setup.R)
dep <- as.data.frame(prep_data[["depvar"]][, c(1, 2)])
colnames(dep) <- c("y1", "y2")

# weighted contributions of the 12 divisions (cat_12 is dropped in A_setup.R)
DIV_IDX <- c(1:11, 13)
wdp <- prep_data[["depvar"]][, -1] * prep_data[["effwgt"]]
colnames(wdp) <- paste0("yw", DIV_IDX)
yk <- colnames(wdp)

data <- build_dl_data(prep_data, dep, wdp, P = P)
X <- dl_X(P); C <- dl_C(P)

# ============================================================================
# 2. BASELINE REGRESSIONS
# ============================================================================
est      <- feols(mk("y1"), data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_food <- feols(mk("y2"), data = data, panel.id = ~ region_id + date_id, vcov = "DK")

# ============================================================================
# 3. CONTRIBUTION DECOMPOSITION (coefficients add up exactly, FWL)
# ============================================================================
est_k <- feols(mk(paste0("c(", paste(yk, collapse = ", "), ")")), data = data,
               panel.id = ~ region_id + date_id, vcov = "DK")
data$yres <- data$y1 - rowSums(as.data.frame(data)[, yk])
est_r <- feols(mk("yres"), data = data, panel.id = ~ region_id + date_id, vcov = "DK")

# check: sum of division coefficients + residual = headline coefficients
gap <- max(abs(coef(est) - (Reduce(`+`, lapply(seq_along(est_k), function(k) coef(est_k[[k]]))) + coef(est_r))))
cat("Adding-up gap (should be ~1e-15):", gap, "\n")

cum_all   <- cum_all_shocks(est)
cum_coeff <- contrib_table(est, est_k, est_r, yk)

# ============================================================================
# 4. FIGURES
# ============================================================================

# -- irf_rustic: cumulative headline IRFs (main text) -------------------------
d_cum <- irf_data(est, cum_effect)
p_rustic <- plot_irf_grid(d_cum, "rustic", axis_title_size = 20, strip_size = 20,
                          axis_text_size = 18, grid = TRUE)
save_fig(p_rustic, "irf_rustic.pdf", width = 10, height = 5.2)

# -- IC_ov: intensity ladder at h = H, food vs headline ------------------------
dd <- data[complete.cases(data[, c("y1", X, C), with = FALSE])]
lad_lab <- c(w1 = "TS", w2 = "STS", w3 = "TY", w4 = "STY",
             r1 = "Moderate", r2 = "Heavy", r3 = "Intense", r4 = "Torrential")

ladder_one <- function(est, outcome) {
  do.call(rbind, lapply(names(lad_lab), function(s) {
    d <- cum_effect(est, s, H = H)[H + 1, ]
    d$family  <- if (startsWith(s, "w")) "Wind" else "Rainfall"
    d$label   <- lad_lab[s]
    d$outcome <- outcome
    d$n_ev    <- sum(dd[[s]] == 1)            # region-months with this category
    d
  }))
}
ladder <- rbind(ladder_one(est_food, "Food"), ladder_one(est, "Headline"))
ladder$label   <- factor(ladder$label, levels = lad_lab)
ladder$family  <- factor(ladder$family, levels = c("Wind", "Rainfall"))
ladder$outcome <- factor(ladder$outcome, levels = c("Food", "Headline"))

pd <- position_dodge(width = 0.45)
p_ladder <- ggplot(ladder, aes(label, 100 * est, colour = outcome)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_errorbar(aes(ymin = 100 * (est - 1.96 * se), ymax = 100 * (est + 1.96 * se)),
                width = 0.15, linewidth = 1, position = pd) +
  geom_point(size = 3, position = pd) +
  geom_text(data = ladder[ladder$outcome == "Food", ],
            aes(y = -Inf, label = paste0("n = ", n_ev)),
            vjust = -0.6, size = 2.7, colour = "grey40") +
  facet_wrap(~ family, scales = "free_x") +
  scale_colour_manual(values = c(Food = "#1F3A5F", Headline = "darkorange2"), name = NULL) +
  labs(x = NULL, y = sprintf("Cumulative effect at h = %d (%%)", H)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        axis.text = element_text(size = 10), legend.text = element_text(size = 10),
        axis.title = element_text(size = 11), strip.text = element_text(size = 12))
save_fig(p_ladder, "IC_ov.pdf", width = 8, height = 4.5)

# -- contribution bars (upper categories) --------------------------------------
shock_lab <- c(w3 = "Typhoon", w4 = "Super typhoon",
               r3 = "Intense rainfall", r4 = "Torrential rainfall")
keep <- function(d) { d <- d[d$shock %in% names(shock_lab), ]
  d$panel <- factor(shock_lab[d$shock], levels = shock_lab); d }
tot <- keep(transform(cum_all, value = 100 * est, lo = 100 * (est - 1.96 * se),
                      hi = 100 * (est + 1.96 * se)))
bars_of <- function(groups) {
  b <- do.call(rbind, lapply(names(groups), function(g)
    data.frame(shock = cum_coeff$treatments, h = cum_coeff$horizon, part = g,
               value = 100 * rowSums(cum_coeff[, groups[[g]], drop = FALSE]))))
  b <- keep(b); b$part <- factor(b$part, levels = names(groups)); b
}

# food / non-food / residual
bars <- bars_of(list(Food = "yw1", `Non-food` = paste0("yw", c(2:11, 13)), Residual = "yres"))
p_fnf <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_ribbon(data = tot, aes(h, ymin = lo, ymax = hi), fill = "grey55", alpha = 0.18) +
  geom_col(data = bars, aes(h, value, fill = part), width = 0.72) +
  geom_line(data = tot, aes(h, value, linetype = "Headline (total)"), colour = "grey10", linewidth = 0.6) +
  geom_point(data = tot, aes(h, value), colour = "grey10", size = 0.9) +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_manual(values = c(Food = "#5A8F3E", `Non-food` = "grey70", Residual = "#D9A441"), name = NULL) +
  scale_linetype_manual(values = c(`Headline (total)` = "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Months after shock", y = "Cumulative effect (%) and contributions (pp)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text = element_text(size = 11, face = "bold"))
save_fig(p_fnf, "hdl_contrib_food_nonfood.pdf", width = 7, height = 5.5)

# all 12 divisions
div_lab <- c(yw1 = "Food & non-alc. beverages", yw2 = "Alcohol & tobacco",
             yw3 = "Clothing & footwear", yw4 = "Housing & utilities",
             yw5 = "Furnishings", yw6 = "Health", yw7 = "Transport",
             yw8 = "Information & comm.", yw9 = "Recreation & culture",
             yw10 = "Education", yw11 = "Restaurants & accom.",
             yw13 = "Personal care & misc.", yres = "Residual")
bars <- bars_of(setNames(as.list(names(div_lab)), div_lab))
pal <- setNames(c("#5A8F3E", "#8E6BAD", "#C26E9E", "#4F7CA8", "#B08B5B", "#3FA7A0",
                  "#E08A2E", "#6C8EBF", "#9DB36A", "#7F7F2E", "#A65D57", "#D9A441", "grey85"),
                div_lab)
p_div <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_col(data = bars, aes(h, value, fill = part), width = 0.72) +
  geom_line(data = tot, aes(h, value), colour = "grey10", linewidth = 0.6) +
  geom_point(data = tot, aes(h, value), colour = "grey10", size = 0.9) +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Months after shock", y = "Cumulative effect (%) and contributions (pp)") +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text = element_text(size = 11, face = "bold"))
save_fig(p_div, "figest_contrib.pdf", width = 8, height = 6.5)

# ============================================================================
# 5. FOOD SHARE OF THE HEADLINE RESPONSE
# ----------------------------------------------------------------------------
# signed share = CE(food contribution) / CE(headline); food + rest = 100%
# ============================================================================
cum_coeff$sign_sh_food <- cum_coeff$yw1 * 100 / cum_coeff$y1
cum_coeff$sign_sh_rest <- rowSums(cum_coeff[, c(paste0("yw", c(2:11, 13)), "yres")]) * 100 / cum_coeff$y1
cum_coeff$gross_sh_food <- abs(cum_coeff$yw1) * 100 /
  rowSums(abs(cum_coeff[, c(paste0("yw", c(2:11, 13)), "yres")]))

H_SHARE <- 2
sh <- cum_coeff[cum_coeff$horizon == H_SHARE & cum_coeff$treatments %in% names(shock_lab),
                c("treatments", "horizon", "y1", "yw1", "sign_sh_food", "sign_sh_rest", "gross_sh_food")]
write.csv(sh, file.path(OUT_EST, "hdl_food_share_h2.csv"), row.names = FALSE)
cat(sprintf("Food signed share at h = %d: all upper = %.1f%%, wind = %.1f%%, rain = %.1f%%\n", H_SHARE,
            mean(sh$sign_sh_food), mean(sh$sign_sh_food[sh$treatments %in% c("w3", "w4")]),
            mean(sh$sign_sh_food[sh$treatments %in% c("r3", "r4")])))

saveRDS(list(est = est, est_food = est_food, cum_coeff = cum_coeff),
        file.path(OUT_EST, "hdl_results.RDS"))
cat("hdl_est.R done.\n")
