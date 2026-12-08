# =============================================================================
# M6_rain_month.R - the month's rain field as stored by rain stage B: maximum
# 24-h TC rainfall over the calendar month, all storms within RAIN_RADIUS_KM
# =============================================================================
MO <- if (exists("MONTH_RAIN")) MONTH_RAIN else MONTH   # month shown (rain)
trks <- lapply(month_storms(MO), storm_track)
sfc  <- field_sf(month_rain_field(MO))
ext  <- event_extent(list(extent = "ph"))
f <- function(v) field_map(sfc, v, RAIN_SCALE, "mm",
                           sprintf("%s - maximum 24-h rainfall over the month", month_lab_m(MO)),
                           "Monthly grid of the rain pipeline (all storms of the calendar month)",
                           tracks_layer_all(trks), FALSE, ext)
save_versions(setNames(lapply(MO$versions, f), MO$versions),
              sprintf("M6_%s_rain_month", month_tag(MO)), MO$width, MO$height,
              desc = sprintf("Rain field of %s as stored by the rain pipeline: maximum 24-h tropical-cyclone rainfall (mm) over the calendar month at each Philippine grid point (IMERG 0.1 deg, cut along the coast), rain within %d km of any active storm centre. Lines: best tracks of the storms of the month. White: no TC rain.", month_lab_m(MO), RAIN_RADIUS_KM))
