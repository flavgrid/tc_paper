# ---- IRF grid: two styles (rustic / modern), grid on/off, cumulative or pointwise ----
library(ggplot2)

cat_lab <- c(w1 = "Tropical storm", w2 = "Severe tropical storm", w3 = "Typhoon", w4 = "Super typhoon",
             r1 = "Moderate rainfall", r2 = "Heavy rainfall", r3 = "Intense rainfall", r4 = "Torrential rainfall")

# pointwise effect (single lag coefficient), same output as cum_effect()
pw_effect <- function(est, shock, H = 12) {
  b <- coef(est); V <- vcov(est)
  do.call(rbind, lapply(0:H, function(h) {
    nm <- paste0(shock, "_l", h)
    data.frame(shock = shock, h = h, est = b[[nm]], se = sqrt(V[nm, nm]))
  }))
}

# stack the 8 panels; fun = cum_effect or pw_effect
irf_data <- function(est, fun = cum_effect, H = 12) {
  d <- do.call(rbind, lapply(names(cat_lab), function(s) { x <- fun(est, s, H); x$shock <- s; x }))
  d$panel  <- factor(cat_lab[d$shock], levels = cat_lab)
  d$family <- ifelse(substr(d$shock, 1, 1) == "w", "Wind", "Rain")
  d
}

plot_irf_grid <- function(d, style = c("rustic", "modern"), grid = TRUE,
                          ylab = "Cumulative effect on headline prices (%)",
                          lw = 1.2, H = max(d$h), band68 = TRUE,
                          axis_title_size = 14, strip_size = 14, axis_text_size = 11) {
  style <- match.arg(style)
  d$y <- 100 * d$est; d$lo95 <- 100 * (d$est - 1.96 * d$se); d$hi95 <- 100 * (d$est + 1.96 * d$se)
  d$lo68 <- 100 * (d$est - d$se);        d$hi68 <- 100 * (d$est + d$se)

  base <- ggplot(d, aes(h, y)) +
    facet_wrap(~ panel, ncol = 4) +
    scale_x_continuous(breaks = seq(0, H, 3), expand = expansion(mult = 0.02)) +
    labs(x = "Months after shock", y = ylab)

  if (style == "rustic") {
    # journal look: black line, dashed 95% bounds, boxed panels, serif
    p <- base +
      geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
      geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "grey85") +
      geom_line(aes(y = lo95), linetype = "dashed", linewidth = 0.5) +
      geom_line(aes(y = hi95), linetype = "dashed", linewidth = 0.5) +
      geom_line(linewidth = lw, colour = "black") +
      theme_bw(base_size = 11, base_family = "serif") +
      theme(strip.background = element_rect(fill = "grey92", colour = "black"),
            strip.text       = element_text(size = 11),
            panel.border     = element_rect(colour = "black"),
            axis.ticks.length = unit(-0.15, "cm"),                 # ticks inside
            axis.text.x = element_text(margin = margin(t = 5)),
            axis.text.y = element_text(margin = margin(r = 5)),
            panel.grid.minor = element_blank())
  } else {
    # modern look: colour by family, 68% + 95% bands, no box, left-aligned titles
    pal <- c(Wind = "#1F4E79", Rain = "#1B7F6B")
    p <- base +
      geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
      geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = family), alpha = 0.15) +
      { if (band68) geom_ribbon(aes(ymin = lo68, ymax = hi68, fill = family), alpha = 0.25) } +
      geom_line(aes(colour = family), linewidth = lw) +
      geom_point(aes(colour = family), size = 1.4) +
      scale_colour_manual(values = pal, guide = "none") +
      scale_fill_manual(values = pal, guide = "none") +
      theme_minimal(base_size = 11) +
      theme(strip.text       = element_text(size = 11, face = "bold", hjust = 0),
            panel.spacing    = unit(1, "lines"),
            axis.title       = element_text(colour = "grey30"),
            panel.grid.minor = element_blank(),
            panel.grid.major.x = element_blank())
  }

  p <- p + theme(axis.title = element_text(size = axis_title_size),
                 strip.text = element_text(size = strip_size),
                 axis.text  = element_text(size = axis_text_size))
  if (!grid) p <- p + theme(panel.grid = element_blank())
  p
}

# ---- usage ----------------------------------------------------------------
# est = headline feols with DK vcov
# d_cum <- irf_data(est, cum_effect)
# d_pw  <- irf_data(est, pw_effect)
#
# plot_irf_grid(d_cum, "rustic")
# plot_irf_grid(d_cum, "modern", grid = FALSE)
# plot_irf_grid(d_cum, "modern", band68 = FALSE)            # 95% band only
# plot_irf_grid(d_cum, "rustic", axis_title_size = 16, strip_size = 15)   # bigger labels
# plot_irf_grid(d_pw,  "modern", ylab = "Effect on monthly headline inflation (pp)")
#
# ggsave("irf_headline_cum.pdf", width = 10, height = 5.2)   # cairo_pdf if serif looks off
