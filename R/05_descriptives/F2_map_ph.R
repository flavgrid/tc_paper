# =============================================================================
# F2_map_ph.R - storms per year at the Philippine grid points (options: FIG2)
# Philippine grid points: see MIN_COVER. With FIG2$clip = TRUE the cells are
# cut along the borders, so the map follows the coastline exactly.
# Colour scale set on these grid points only.
# =============================================================================

cells   <- fread(CELLS_CSV)[ph == TRUE]
g       <- make_grid(GRID)
borders <- ph_borders()
bb      <- st_bbox(borders)
pad     <- g$res
tiles   <- cells_sf(cells, g$res, clip_to = if (isTRUE(FIG2$clip)) borders else NULL)
tiles$storms_per_year <- na0(tiles$storms_per_year)

f2_plot <- function(version) {
  ggplot() +
    geom_sf(data = tiles, aes(fill = storms_per_year), colour = NA) +
    geom_sf(data = borders, fill = NA, colour = border_colour(version), linewidth = 0.2) +
    fill_scale(version, FIG2) +
    coord_sf(xlim = unname(c(bb["xmin"], bb["xmax"])) + c(-pad, pad),
             ylim = unname(c(bb["ymin"], bb["ymax"])) + c(-pad, pad), expand = FALSE) +
    labs(x = NULL, y = NULL, title = ttl("Storms per year, Philippine grid points"),
         subtitle = ttl(sprintf("Storms entering the PAR, %d-%d, passing within %d km",
                                FY, LY, RADIUS_KM))) +
    theme_fig() + legend_bar()
}

save_versions(setNames(lapply(FIG2$versions, f2_plot), FIG2$versions),
              "F2_map_ph", FIG2$width, FIG2$height,
              desc = sprintf(paste(
                "Storms per year at each Philippine grid point (%g deg cells touching land, cut along the coast).",
                "Storms: IBTrACS West Pacific storms %d-%d with at least one fix inside the PAR; a storm counts",
                "once at a grid point when its interpolated centre (every %g h) passes within %d km. White: zero."),
                GRID$res, FY, LY, DT_HOURS, RADIUS_KM))
