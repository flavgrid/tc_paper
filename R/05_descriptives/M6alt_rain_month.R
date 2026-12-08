# =============================================================================
# M6alt_rain_month.R - M6 with a capped colour scale (RAIN_CAP, e.g. 300 mm)
# Same field as M6 (rain pipeline monthly grid: maximum 24-h TC rainfall);
# values above the cap take the top colour and the legend ends at "cap+".
# A fixed scale makes maps of different months, or PAGASA maps, comparable.
# =============================================================================
MO <- if (exists("MONTH_RAIN")) MONTH_RAIN else MONTH   # month shown (rain)

trks <- lapply(month_storms(MO), storm_track)
sfc  <- field_sf(month_rain_field(MO))
ext  <- event_extent(list(extent = "ph"))
cap  <- RAIN_CAP$max
brk  <- seq(0, cap, by = RAIN_CAP$step)
lab  <- c(head(as.character(brk), -1), paste0(cap, "+"))
cat(sprintf("M6alt: %d%% of the land cells with TC rain are above %g mm\n",
            round(100 * mean(sfc$value > cap, na.rm = TRUE)), cap))

capped_scale <- function(version) {
  if (version == "colour")
    scale_fill_viridis_c(option = RAIN_SCALE$palette, direction = RAIN_SCALE$direction, name = "mm",
                         limits = c(0, cap), breaks = brk, labels = lab,
                         oob = scales::squish, na.value = "white")
  else
    scale_fill_gradient(low = "grey90", high = "black", name = "mm",
                        limits = c(0, cap), breaks = brk, labels = lab,
                        oob = scales::squish, na.value = "white")
}

m6alt_plot <- function(version) {
  ggplot() +
    geom_sf(data = sfc, aes(fill = value), colour = NA) +
    geom_sf(data = ph_borders(), fill = NA, colour = border_colour(version), linewidth = 0.15) +
    tracks_layer_all(trks) +
    capped_scale(version) +
    coord_sf(xlim = ext$x, ylim = ext$y, expand = FALSE) +
    labs(x = NULL, y = NULL,
         title = ttl(sprintf("%s - maximum 24-h rainfall over the month", month_lab_m(MO)))) +
    theme_fig() + legend_bar()
}

save_versions(setNames(lapply(MO$versions, m6alt_plot), MO$versions),
              sprintf("M6alt_%s_rain_month", month_tag(MO)), MO$width, MO$height,
              desc = sprintf(paste(
                "As M6 (rain pipeline monthly grid, %s: maximum 24-h TC rainfall at each Philippine grid point,",
                "rain within %d km of any active storm centre), with the colour scale fixed at 0-%g mm;",
                "values above %g mm take the top colour (legend: %g+). White: no TC rain."),
                month_lab_m(MO), RAIN_RADIUS_KM, cap, cap, cap))
