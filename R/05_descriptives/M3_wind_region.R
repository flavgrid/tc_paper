# =============================================================================
# M3_wind_region.R - panel value of the month by region (wind_max)
# =============================================================================
MO <- if (exists("MONTH_WIND")) MONTH_WIND else MONTH   # month shown (wind)
trks <- lapply(month_storms(MO), storm_track)
m    <- region_month(PANEL_WIND, "wind_max", ev = MO)
print(data.table(region = m$region, wind_max = round(m$value, 1))[order(-wind_max)])
ext  <- event_extent(list(extent = "ph"))
f <- function(v) region_map(m, v, WIND_SCALE, "m/s", sprintf("%s - peak wind by region", month_lab_m(MO)),
                            "Region-month value of the panel", tracks_layer_all(trks), ext)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M3_%s_wind_region", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Region-month peak wind (m/s) of %s in the wind panel (wind_max: highest grid-point wind in the region over the month's storms). Lines: best tracks of the month's storms. White: no storm.", month_lab_m(MO)))
