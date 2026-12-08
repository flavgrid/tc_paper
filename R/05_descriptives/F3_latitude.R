# =============================================================================
# F3_latitude.R - Philippine grid points against latitude (options: FIG3)
# One point per Philippine grid point; optional fitted line (FIG3$fit).
# =============================================================================

cells <- fread(CELLS_CSV)[ph == TRUE]

f3_plot <- function(version) {
  col <- if (version == "colour") FIG3$point_colour else "grey25"
  p <- ggplot(cells, aes(lat, storms_per_year)) +
    geom_point(colour = col, size = FIG3$point_size, alpha = 0.7)
  if (FIG3$fit %in% c("lm", "loess"))
    p <- p + geom_smooth(method = FIG3$fit, formula = y ~ x, se = isTRUE(FIG3$fit_se),
                         colour = "black", fill = "grey75", linewidth = 0.8)
  p + labs(x = "Latitude (degrees north)", y = "Storms per year",
           title = ttl("Storms per year at Philippine grid points, by latitude"),
           subtitle = ttl(sprintf("Storms entering the PAR, %d-%d, passing within %d km",
                                  FY, LY, RADIUS_KM))) +
    theme_fig()
}

save_versions(setNames(lapply(FIG3$versions, f3_plot), FIG3$versions),
              "F3_latitude", FIG3$width, FIG3$height,
              desc = sprintf(paste(
                "Storms per year at each Philippine grid point (one dot per %g deg cell touching land) against",
                "the latitude of the cell. Same storms and counting rule as F2 (PAR storms %d-%d, within %d km).",
                "Fit: %s."), GRID$res, FY, LY, RADIUS_KM, FIG3$fit))
