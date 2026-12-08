# =============================================================================
# F4_regions.R - storms that passed each region, FY..LY (options: FIG4)
# A storm counts for a region when its centre came within RADIUS_KM of at
# least one grid point of the region; each storm counts once per region.
# Outputs: F4_regions_map_<version>, F4_regions_bars_<version>, F4_regions.csv
# =============================================================================

N_YEARS <- LY - FY + 1
hits <- readRDS(HITS_RDS)
memb <- readRDS(REGIONS_RDS)

borders <- ph_borders()
borders$region <- borders[[PH_FIELD]]
s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
reg_sf <- suppressMessages(aggregate(borders["region"], by = list(name = borders$region), FUN = function(x) x[1]))
reg_sf$region <- reg_sf$name
lab_xy <- suppressWarnings(st_coordinates(st_point_on_surface(reg_sf)))
suppressMessages(sf_use_s2(s2))

tot <- merge(hits, memb, by = "cell", allow.cartesian = TRUE)[, .(storms = uniqueN(SID)), by = region]
tot <- tot[data.table(region = reg_sf$region), on = "region"]
tot[is.na(storms), storms := 0L]
tot[, per_year := storms / N_YEARS]
tot <- merge(tot, data.table(region = reg_sf$region, lon = lab_xy[, 1], lat = lab_xy[, 2]), by = "region")
setorder(tot, -lat)
fwrite(tot[, .(region, storms, per_year, lat)], file.path(FIG_DIR, "F4_regions.csv"))
print(tot[, .(region, storms, per_year = round(per_year, 2))])

sub_txt <- sprintf("Storms entering the PAR, within %d km of the region", RADIUS_KM)
title_txt <- sprintf("Tropical cyclones per region, %d-%d", FY, LY)

# -- map ----------------------------------------------------------------------------
# label without a border: the argument is `linewidth` from ggplot2 3.5.0, `label.size` before
no_box_border <- if (utils::packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0) else list(label.size = 0)
reg_map <- merge(reg_sf, as.data.frame(tot[, .(region, storms)]), by = "region")
f4_map <- function(version) {
  p <- ggplot(reg_map) +
    geom_sf(aes(fill = na0(storms)), colour = border_colour(version), linewidth = 0.2) +
    fill_scale(version, FIG4, name = "Storms")
  if (isTRUE(FIG4$labels))
    p <- p + do.call(geom_label, c(list(data = tot, mapping = aes(lon, lat, label = storms), size = 2.6,
                                        label.padding = unit(0.12, "lines"), fill = "white", alpha = 0.85),
                                   no_box_border))
  p + labs(x = NULL, y = NULL, title = ttl(title_txt), subtitle = ttl(sub_txt)) + theme_fig() + legend_bar()
}

# -- bars ---------------------------------------------------------------------------
f4_bars <- function(version) {
  p <- ggplot(tot, aes(storms, factor(region, levels = rev(tot$region)))) +
    geom_col(fill = if (version == "colour") FIG4$bar_colour else "grey35", width = 0.7)
  if (isTRUE(FIG4$labels))
    p <- p + geom_text(aes(label = storms), hjust = -0.25, size = 3)
  p + scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = sprintf("Storms, %d-%d", FY, LY), y = NULL,
         title = ttl(title_txt), subtitle = ttl(paste0(sub_txt, ", north to south"))) +
    theme_fig() + theme(panel.grid.major.y = element_blank())
}

if ("map" %in% FIG4$types)
  save_versions(setNames(lapply(FIG4$versions, f4_map), FIG4$versions),
                "F4_regions_map", FIG4$width_map, FIG4$height_map,
                desc = sprintf(paste(
                  "Number of storms that passed each region, %d-%d: PAR storms whose interpolated centre came",
                  "within %d km of at least one grid point of the region (each storm once per region;",
                  "a storm can count for several regions). Number printed on each region."), FY, LY, RADIUS_KM))
if ("bars" %in% FIG4$types)
  save_versions(setNames(lapply(FIG4$versions, f4_bars), FIG4$versions),
                "F4_regions_bars", FIG4$width_bars, FIG4$height_bars,
                desc = sprintf("As F4_regions_map, as bars, regions north to south (%d-%d, %d km).", FY, LY, RADIUS_KM))
