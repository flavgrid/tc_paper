# =============================================================================
# F5_season_wind.R - wind classes by calendar month, Luzon / Visayas / Mindanao
# One figure per scheme in SEASON$schemes (main, two classes, with Below TS).
# Wind panel (wind_max). See SEASON$unit for what a bar counts.
# =============================================================================

sg <- if (SEASON$unit == "storms") storm_group_wind()

for (sid in names(SEASON$schemes)) {
  sch <- SEASON$schemes[[sid]]
  f <- if (SEASON$unit == "storms") count_storm_classes(copy(sg), sch$wind, sch$wind_below)
       else season_freq(PANEL_WIND, "wind_max", sch$wind, sch$wind_below)
  plots <- setNames(lapply(SEASON$versions, function(v)
    season_bars(f, v, sch$wind, WIND_SCALE, sch$wind_below)), SEASON$versions)
  what <- if (SEASON$unit == "storms")
    "average number of storms per year in each class in that calendar month; a storm counts once per island group, in the class of its peak wind over the group's regions (month: the wind panel's month for the storm)"
  else if (SEASON$unit == "region_mean")
    paste0(region_mean_desc(), " (region-month panel values; each region-month counted once, in its class)")
  else if (SEASON$unit == "region")
    "average number of the island group's regions in each class per calendar month"
  else sprintf("%s of the %d years in which at least one region of the island group reached each class in that calendar month (each year counted once, in its highest class)",
               if (SEASON$y == "years") "number" else "percent", LY - FY + 1)
  save_versions(plots, sprintf("F5_season_wind_%s", sid), SEASON$width, SEASON$height,
                desc = sprintf(paste(
                  "Wind by calendar month and island group (Luzon, Visayas, Mindanao), %d-%d: %s.",
                  "Classes of the region-month peak wind (wind panel): %s at %s m/s%s."),
                  FY, LY, what, paste(sch$wind$labels, collapse = ", "),
                  paste(sch$wind$breaks, collapse = " / "),
                  if (is.null(sch$wind_below)) "" else sprintf("; %s: storm wind under %g m/s (grey)",
                                                              sch$wind_below, sch$wind$breaks[1])))
}
