# =============================================================================
# M4_wind_class.R - M3 in classes (WIND_CLASSES)
# =============================================================================
MO <- if (exists("MONTH_WIND")) MONTH_WIND else MONTH   # month shown (wind)
trks <- lapply(month_storms(MO), storm_track)
m    <- region_month(PANEL_WIND, "wind_max", ev = MO)
print(table(to_class(m$value, WIND_CLASSES)))
ext  <- event_extent(list(extent = "ph"))
f <- function(v) region_map(m, v, WIND_SCALE, "m/s", sprintf("%s - wind class by region", month_lab_m(MO)),
                            "Region-month value of the panel, in classes", tracks_layer_all(trks), ext,
                            classes = WIND_CLASSES)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M4_%s_wind_class", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Region-month peak wind of %s (as M3) in classes: %s at %s m/s; Below: storm wind under %g m/s (grey); None: no storm (white).", month_lab_m(MO), paste(WIND_CLASSES$labels, collapse = ", "), paste(WIND_CLASSES$breaks, collapse = " / "), WIND_CLASSES$breaks[1]))
