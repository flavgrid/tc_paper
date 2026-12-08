# =============================================================================
# M7_rain_region.R - panel value of the month by region (RAIN_VAR)
# =============================================================================
MO <- if (exists("MONTH_RAIN")) MONTH_RAIN else MONTH   # month shown (rain)
trks <- lapply(month_storms(MO), storm_track)
m    <- region_month(PANEL_RAIN, RAIN_VAR, ev = MO)
print(data.table(region = m$region, value = round(m$value))[order(-value)])
ext  <- event_extent(list(extent = "ph"))
f <- function(v) region_map(m, v, RAIN_SCALE, "mm",
                            sprintf("%s - maximum 24-h rainfall by region", month_lab_m(MO)),
                            "Region-month value of the panel", tracks_layer_all(trks), ext)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M7_%s_rain_region", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Region-month maximum 24-h tropical-cyclone rainfall (mm) of %s in the rain panel (%s: wettest grid point of the region). Lines: best tracks of the month's storms. White: no TC rain.", month_lab_m(MO), RAIN_VAR))
