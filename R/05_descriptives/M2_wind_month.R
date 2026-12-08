# =============================================================================
# M2_wind_month.R - the month's wind field: maximum over its storms, per cell
# (the month value the regional measures are built from)
# =============================================================================
MO <- if (exists("MONTH_WIND")) MONTH_WIND else MONTH   # month shown (wind)
trks <- lapply(month_storms(MO), storm_track)
fl   <- lapply(trks, event_wind_field)
f0   <- fl[[1]][, .(lon, lat, region, res)]
f0[, value := do.call(pmax, lapply(fl, `[[`, "value"))]
sfc  <- field_sf(f0)
ext  <- event_extent(list(extent = "ph"))
f <- function(v) field_map(sfc, v, WIND_SCALE, "m/s",
                           sprintf("%s - maximum wind over the month", month_lab_m(MO)),
                           paste("Storms:", paste(vapply(trks, `[[`, "", "label"), collapse = ", ")),
                           tracks_layer_all(trks), FALSE, ext)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M2_%s_wind_month", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Wind field of %s: at each Philippine grid point (0.1 deg, cut along the coast), the highest modelled peak wind (m/s) over the storms the wind panel assigns to that month (%s). Lines: their best tracks. White: no wind.", month_lab_m(MO), paste(vapply(trks, `[[`, "", "label"), collapse = ", ")))
