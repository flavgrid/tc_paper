# =============================================================================
# F6_season_rain.R - rain classes by calendar month, Luzon / Visayas / Mindanao
# One figure per scheme in SEASON$schemes that defines rain classes.
# Rain panel (RAIN_VAR). See SEASON$unit for what a bar counts.
# =============================================================================

sg <- if (SEASON$unit == "storms") storm_group_rain()

for (sid in names(SEASON$schemes)) {
  sch <- SEASON$schemes[[sid]]
  if (is.null(sch$rain)) next
  f <- if (SEASON$unit == "storms") count_storm_classes(copy(sg), sch$rain, sch$rain_below)
       else season_freq(PANEL_RAIN, RAIN_VAR, sch$rain, sch$rain_below)
  plots <- setNames(lapply(SEASON$versions, function(v)
    season_bars(f, v, sch$rain, RAIN_SCALE, sch$rain_below)), SEASON$versions)
  what <- if (SEASON$unit == "storms")
    sprintf("average number of storms per year in each class in that calendar month; a storm counts once per island group, in the class of its maximum 24-h rainfall over the group's grid points (IMERG within %d km of that storm only)", RAIN_RADIUS_KM)
  else if (SEASON$unit == "region_mean")
    paste0(region_mean_desc(), " (region-month panel values; each region-month counted once, in its class)")
  else if (SEASON$unit == "region")
    "average number of the island group's regions in each class per calendar month"
  else sprintf("%s of the %d years in which at least one region of the island group reached each class in that calendar month (each year counted once, in its highest class)",
               if (SEASON$y == "years") "number" else "percent", LY - FY + 1)
  save_versions(plots, sprintf("F6_season_rain_%s", sid), SEASON$width, SEASON$height,
                desc = sprintf(paste(
                  "Tropical-cyclone rainfall by calendar month and island group (Luzon, Visayas, Mindanao),",
                  "%d-%d: %s. Classes of the region-month maximum 24-h TC rainfall (%s): %s at %s mm%s."),
                  FY, LY, what, RAIN_VAR, paste(sch$rain$labels, collapse = ", "),
                  paste(sch$rain$breaks, collapse = " / "),
                  if (is.null(sch$rain_below)) "" else sprintf("; %s: TC rain under %g mm (grey)",
                                                              sch$rain_below, sch$rain$breaks[1])))
}
