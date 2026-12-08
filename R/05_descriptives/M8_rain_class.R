# =============================================================================
# M8_rain_class.R - M7 in classes (RAIN_CLASSES)
# =============================================================================
MO <- if (exists("MONTH_RAIN")) MONTH_RAIN else MONTH   # month shown (rain)
trks <- lapply(month_storms(MO), storm_track)
m    <- region_month(PANEL_RAIN, RAIN_VAR, ev = MO)
print(table(to_class(m$value, RAIN_CLASSES)))
ext  <- event_extent(list(extent = "ph"))
f <- function(v) region_map(m, v, RAIN_SCALE, "mm", sprintf("%s - rain class by region", month_lab_m(MO)),
                            "Region-month value of the panel, in classes", tracks_layer_all(trks), ext,
                            classes = RAIN_CLASSES)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M8_%s_rain_class", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Region-month maximum 24-h rainfall of %s (as M7) in classes: %s at %s mm; Below: TC rain under %g mm (grey); None: no TC rain (white).", month_lab_m(MO), paste(RAIN_CLASSES$labels, collapse = ", "), paste(RAIN_CLASSES$breaks, collapse = " / "), RAIN_CLASSES$breaks[1]))
