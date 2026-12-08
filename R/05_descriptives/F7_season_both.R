# =============================================================================
# F7_season_both.R - F5 and F6 in one figure: wind (top row) and rain (bottom
# row) by calendar month, Luzon / Visayas / Mindanao, same y-axis by default.
# Options: SEASON_BOTH (scheme, shared_y); counting as SEASON$unit.
# =============================================================================

sch <- SEASON$schemes[[SEASON_BOTH$scheme]]
rain_cl    <- if (is.null(sch$rain)) SEASON$schemes$main$rain else sch$rain
rain_below <- if (is.null(sch$rain)) SEASON$schemes$main$rain_below else sch$rain_below

get_freq <- function(kind) {
  if (SEASON$unit == "storms") {
    g <- if (kind == "wind") storm_group_wind() else storm_group_rain()
    count_storm_classes(g, if (kind == "wind") sch$wind else rain_cl,
                        if (kind == "wind") sch$wind_below else rain_below)
  } else if (kind == "wind") season_freq(PANEL_WIND, "wind_max", sch$wind, sch$wind_below)
  else season_freq(PANEL_RAIN, RAIN_VAR, rain_cl, rain_below)
}
fw <- get_freq("wind")[, hazard := "Wind"]
fr <- get_freq("rain")[, hazard := "Rain"]
lev <- c(levels(fw$cls), levels(fr$cls))
f <- rbind(fw[, cls := as.character(cls)], fr[, cls := as.character(cls)])
f[, `:=`(cls = factor(cls, levels = lev), hazard = factor(hazard, levels = c("Wind", "Rain")))]

f7_plot <- function(version) {
  cols <- c(season_colours(version, sch$wind, WIND_SCALE, sch$wind_below),
            season_colours(version, rain_cl, RAIN_SCALE, rain_below))
  if (!is.null(sch$wind_below) && !is.null(rain_below))     # two greys, told apart
    cols[rain_below] <- if (version == "colour") "grey88" else "grey95"
  ylab <- switch(SEASON$unit, storms = "Storms per year (average)",
                 region_mean = region_mean_label(),
                 region = "Regions per month (average)",
                 group = if (SEASON$y == "years") sprintf("Number of years (out of %d)", LY - FY + 1)
                         else "Percent of years")
  ggplot(f, aes(month_abb(month), freq, fill = cls)) +
    geom_col(width = 0.75, colour = if (version == "grey") "grey30" else NA, linewidth = 0.15) +
    facet_grid(hazard ~ group, scales = if (isTRUE(SEASON_BOTH$shared_y)) "fixed" else "free_y") +
    scale_fill_manual(values = cols, name = NULL, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 6.5), strip.text = element_text(size = 10),
          panel.spacing.x = unit(SEASON$panel_gap, "lines"),
          panel.spacing.y = unit(SEASON$panel_gap / 2, "lines")) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))
}

save_versions(setNames(lapply(SEASON$versions, f7_plot), SEASON$versions),
              sprintf("F7_season_both_%s", SEASON_BOTH$scheme), SEASON_BOTH$width, SEASON_BOTH$height,
              desc = sprintf(paste(
                "Wind (top) and tropical-cyclone rainfall (bottom) by calendar month and island group, %d-%d,",
                "%s y-axis. Wind classes: %s at %s m/s; rain classes: %s at %s mm. Counting: %s (as F5 and F6)."),
                FY, LY, if (isTRUE(SEASON_BOTH$shared_y)) "same" else "separate",
                paste(sch$wind$labels, collapse = ", "), paste(sch$wind$breaks, collapse = " / "),
                paste(rain_cl$labels, collapse = ", "), paste(rain_cl$breaks, collapse = " / "),
                switch(SEASON$unit, region_mean = region_mean_desc(), storms = "storms per year",
                       region = "regions per month", group = "years reaching the class")))

# -- the two rows as separate figures (LaTeX subfigures), same y-axis ---------------
if (isTRUE(SEASON_BOTH$separate)) {
  top <- max(f[, .(h = sum(freq)), by = .(hazard, group, month)]$h) * 1.03
  one_row <- function(hz, version) {
    cl  <- if (hz == "Wind") sch$wind else rain_cl
    bl  <- if (hz == "Wind") sch$wind_below else rain_below
    sc  <- if (hz == "Wind") WIND_SCALE else RAIN_SCALE
    fx  <- f[hazard == hz]; fx[, cls := droplevels(cls)]
    season_bars(fx, version, cl, sc, bl) + coord_cartesian(ylim = c(0, top), expand = FALSE)
  }
  for (hz in c("Wind", "Rain")) {
    tag <- if (hz == "Wind") "F7a_season_wind" else "F7b_season_rain"
    save_versions(setNames(lapply(SEASON$versions, function(v) one_row(hz, v)), SEASON$versions),
                  sprintf("%s_%s", tag, SEASON_BOTH$scheme), SEASON_BOTH$width_single, SEASON_BOTH$height_single,
                  desc = sprintf("%s row of F7_season_both_%s as its own figure, on the same y-axis as the %s row (0-%.2f), for LaTeX subfigures.",
                                 hz, SEASON_BOTH$scheme, if (hz == "Wind") "rain" else "wind", top))
  }
}
