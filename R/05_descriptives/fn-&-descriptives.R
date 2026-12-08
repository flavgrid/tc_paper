# =============================================================================
# fn-&-descriptive1.R - helpers for the descriptive1 scripts
# =============================================================================

CELLS_CSV   <- file.path(DATA_DIR, "track_density_cells.csv")
HITS_RDS    <- file.path(DATA_DIR, "track_density_hits.rds")       # storm x grid point
REGIONS_RDS <- file.path(DATA_DIR, "track_density_regions.rds")    # grid points of each region

# -- distance (km) between points, element-wise --------------------------------
haversine <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
       cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371 * 2 * atan2(sqrt(a), sqrt(1 - a))
}

# -- regular grid: cells numbered column by column, south to north ------------
make_grid <- function(spec) {
  lons <- seq(spec$lon_min, spec$lon_max, by = spec$res)
  lats <- seq(spec$lat_min, spec$lat_max, by = spec$res)
  list(lons = lons, lats = lats, nlat = length(lats), nlon = length(lons), res = spec$res,
       lon = rep(lons, each = length(lats)), lat = rep(lats, times = length(lons)))
}

# -- PAR polygon ------------------------------------------------------------------
par_sf <- function() st_sf(geometry = st_sfc(st_polygon(list(PAR_COORDS)), crs = 4326))

# -- Philippine borders -----------------------------------------------------------
ph_borders <- function() st_transform(st_make_valid(st_read(PH_SHP, quiet = TRUE)), 4326)

# -- share of each grid cell inside the borders (0 to 1), grid cell order -----
grid_template <- function(g) {
  half <- g$res / 2
  rast(nrows = g$nlat, ncols = g$nlon,
       ext = ext(min(g$lons) - half, max(g$lons) + half,
                 min(g$lats) - half, max(g$lats) + half),
       crs = "EPSG:4326")
}
cell_cover <- function(g, borders) {
  tmpl <- grid_template(g)
  v   <- aggregate(vect(borders))                 # one dissolved polygon
  r   <- rasterize(v, tmpl, cover = TRUE, background = 0)
  m   <- as.matrix(r, wide = TRUE)               # rows north to south
  m   <- m[nrow(m):1, , drop = FALSE]            # south to north, like the grid
  out <- as.vector(m)
  out[is.na(out)] <- 0
  out
}

# -- grid cells as polygons, optionally cut along the borders -----------------
cells_sf <- function(dt, res, clip_to = NULL) {
  h <- res / 2
  geom <- st_sfc(lapply(seq_len(nrow(dt)), function(i) {
    x <- dt$lon[i]; y <- dt$lat[i]
    st_polygon(list(matrix(c(x - h, y - h, x + h, y - h, x + h, y + h, x - h, y + h, x - h, y - h),
                           ncol = 2, byrow = TRUE)))
  }), crs = 4326)
  out <- st_sf(dt, geometry = geom)
  if (is.null(clip_to)) return(out)
  s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(s2)))
  land <- suppressMessages(st_union(st_make_valid(clip_to)))
  suppressMessages(suppressWarnings(st_intersection(out, land)))
}

# -- coastline for a lon/lat box (needs rnaturalearth) --------------------------
coastline <- function(spec) {
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(s2)))
  suppressMessages(suppressWarnings(st_crop(world, xmin = spec$lon_min, xmax = spec$lon_max,
                                            ymin = spec$lat_min, ymax = spec$lat_max)))
}

# -- figure helpers -----------------------------------------------------------------
ttl <- function(x) if (isTRUE(SHOW_TITLES)) x else NULL

#' Saves each version and records it in FIG_DIR/figure_list.csv (+ .md):
#' one row per file, with the description given by the script.
save_versions <- function(plots, name, width, height, desc = "") {
  for (v in names(plots)) for (fmt in FIG_FORMATS) {
    f <- file.path(FIG_DIR, sprintf("%s_%s.%s", name, v, fmt))
    ggsave(f, plots[[v]], width = width, height = height, dpi = 300, bg = "white")
  }
  register_figures(sprintf("%s_%s", name, names(plots)), desc)
  cat("Saved", name, ":", paste(names(plots), collapse = ", "), "\n")
}

register_figures <- function(files, desc) {
  reg_csv <- file.path(FIG_DIR, "figure_list.csv")
  reg <- if (file.exists(reg_csv)) fread(reg_csv, colClasses = "character") else
         data.table(figure = character(), description = character(), updated = character())
  new <- data.table(figure = files, description = gsub("\\s+", " ", desc),
                    updated = format(Sys.time(), "%Y-%m-%d %H:%M"))
  reg <- rbind(reg[!figure %in% files], new)
  setorder(reg, figure)
  fwrite(reg, reg_csv)
  writeLines(c("# Figures", "", sprintf("**%s**  \n%s  \n_updated %s_\n", reg$figure, reg$description, reg$updated)),
             file.path(FIG_DIR, "figure_list.md"))
}

# -- zero = no colour (white); legends under the Philippine maps ---------------------
na0 <- function(x) replace(x, !is.na(x) & x <= 0, NA)

legend_bar <- function() list(
  theme(legend.position = LEGEND$position, legend.title = element_text(size = 9)),
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
                                barwidth = unit(LEGEND$bar_width, "cm"),
                                barheight = unit(LEGEND$bar_height, "cm"))))

legend_keys <- function() list(
  theme(legend.position = LEGEND$position),
  guides(fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5)))

fill_scale <- function(version, opt, name = "Storms\nper year", limits = NULL) {
  if (version == "colour")
    scale_fill_viridis_c(option = opt$palette, direction = opt$direction, name = name, limits = limits,
                         na.value = "white")
  else
    scale_fill_gradient(low = "grey90", high = "black", name = name, limits = limits, na.value = "white")
}

border_colour <- function(version) if (version == "colour") "grey15" else "grey40"

theme_fig <- function() theme_minimal() + theme(panel.grid.minor = element_blank())

# =============================================================================
# Event figures (E scripts)
# =============================================================================

# -- best track of the event: SID + track line ---------------------------------
# IBTrACS read once per session (the E / M scripts look up several storms)
ibt_read <- local({
  cache <- NULL
  function() {
    if (is.null(cache))
      cache <<- fread(IBTRACS_CSV, select = c("SID", "BASIN", "SEASON", "NAME", "ISO_TIME", "LAT", "LON"))
    cache
  }
})

event_track <- function(ev = EVENT) {
  ibt <- copy(ibt_read())
  ibt <- if (!is.null(ev$sid)) ibt[SID == ev$sid]          # explicit storm id wins
         else ibt[BASIN == "WP" & toupper(NAME) == toupper(ev$name) &
                  suppressWarnings(as.numeric(SEASON)) == ev$season]
  if (!nrow(ibt)) stop(sprintf("No storm %s in season %d in IBTrACS", ev$name, ev$season))
  sid <- unique(ibt$SID)
  if (length(sid) > 1) stop(sprintf("Several storms named %s in %d: %s. Set EVENT$sid to one of them.",
                                    ev$name, ev$season, paste(sid, collapse = ", ")))
  ibt[, `:=`(lat = as.numeric(LAT), lon = as.numeric(LON))]
  ibt[lon < 0, lon := lon + 360]
  setorder(ibt, ISO_TIME)
  line <- st_sf(geometry = st_sfc(st_linestring(as.matrix(ibt[, .(lon, lat)])), crs = 4326))
  nm <- tools::toTitleCase(tolower(ibt$NAME[1]))
  list(sid = sid, line = line, fixes = ibt[, .(time = ISO_TIME, lat, lon)],
       tag = if (is.null(ev$sid)) event_tag(ev) else tolower(sid),
       label = sprintf("%s (%s)", nm, substr(ibt$ISO_TIME[1], 1, 4)))
}

track_layer <- function(trk) {
  if (!isTRUE(TRACK_STYLE$show)) return(NULL)
  geom_sf(data = trk$line, colour = TRACK_STYLE$colour, linetype = TRACK_STYLE$linetype,
          linewidth = TRACK_STYLE$linewidth, inherit.aes = FALSE)
}

# -- regions (one polygon per region) ------------------------------------------
ph_regions <- function() {
  b <- ph_borders()
  b$region <- b[[PH_FIELD]]
  s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(s2)))
  r <- suppressMessages(aggregate(b["region"], by = list(name = b$region), FUN = function(x) x[1]))
  r$region <- r$name
  r[, "region"]
}

# -- one month of a panel, joined to the regions --------------------------------
region_month <- function(panel_file, var, ev = EVENT) {
  p <- fread(panel_file)
  if (!var %in% names(p)) stop(sprintf("Column %s not in %s", var, panel_file))
  if (!"region" %in% names(p)) stop("The panel needs a 'region' column (region names)")
  p <- p[year == ev$year & month == ev$month, .(region, value = get(var))]
  r <- ph_regions()
  miss <- setdiff(r$region, p$region)
  if (length(miss)) warning("Regions not in the panel: ", paste(miss, collapse = ", "))
  m <- merge(r, as.data.frame(p), by = "region", all.x = TRUE)
  m$value[is.na(m$value)] <- 0
  m
}

# -- classes: "None" below the first break ---------------------------------------
to_class <- function(x, cl) {
  lab <- as.character(cut(x, c(cl$breaks, Inf), cl$labels, right = FALSE))
  lab[is.na(lab)] <- "Below"
  lab[is.na(x) | x <= 0] <- "None"
  factor(lab, levels = c("None", "Below", cl$labels))
}

class_colours <- function(version, cl, palette, direction) {
  k <- length(cl$labels)
  cols <- if (version == "colour")
    viridisLite::viridis(k + 2, option = palette, direction = direction)[2:(k + 1)]
  else grey.colors(k, start = 0.6, end = 0.05)
  c(None = "white", Below = if (version == "colour") "grey80" else "grey88", setNames(cols, cl$labels))
}

continuous_scale <- function(version, sc, name) {
  if (version == "colour")
    scale_fill_viridis_c(option = sc$palette, direction = sc$direction, name = name,
                         limits = sc$limits, na.value = "white")
  else
    scale_fill_gradient(low = "grey90", high = "black", name = name,
                        limits = sc$limits, na.value = "white")
}

# -- map extent -------------------------------------------------------------------
event_extent <- function(ev = EVENT, grid_spec = NULL) {
  if (ev$extent == "grid" && !is.null(grid_spec))
    return(list(x = c(grid_spec$lon_min, grid_spec$lon_max), y = c(grid_spec$lat_min, grid_spec$lat_max)))
  bb <- st_bbox(ph_borders())
  list(x = unname(c(bb["xmin"], bb["xmax"])) + c(-0.3, 0.3),
       y = unname(c(bb["ymin"], bb["ymax"])) + c(-0.3, 0.3))
}

event_tag <- function(ev = EVENT) tolower(sprintf("%s%d", ev$name, ev$season))
month_lab <- function(ev = EVENT) sprintf("%s %d", month.name[ev$month], ev$year)

class_legend <- function(cl, unit) {
  if (isTRUE(LEGEND$class_ranges)) {
    b <- c(cl$breaks, Inf)
    rng <- vapply(seq_along(cl$labels), function(i)
      if (is.finite(b[i + 1])) sprintf("%s (%g-%g %s)", cl$labels[i], b[i], b[i + 1], unit)
      else sprintf("%s (%g %s or more)", cl$labels[i], b[i], unit), "")
  } else rng <- cl$labels
  c(None = "None", Below = sprintf("Below %s", cl$labels[1]), setNames(rng, cl$labels))
}
storm_title <- function(ev = EVENT) sprintf("%s (%d)", tools::toTitleCase(tolower(ev$name)), ev$season)

# -- region of each cell of a regular grid (cells numbered column by column,
#    south to north): the region covering the largest part of the cell; NA
#    for cells that touch no region. Cached per grid in DATA_DIR. ------------------
assign_regions <- function(lons, lats, tag) {
  f <- file.path(DATA_DIR, sprintf("regions_of_cells_%s.rds", tag))
  key <- list(lons = range(lons), lats = range(lats), n = c(length(lons), length(lats)),
              shp = PH_SHP, field = PH_FIELD)
  if (file.exists(f)) { o <- readRDS(f); if (identical(o$key, key)) return(o$region) }
  res  <- abs(lons[2] - lons[1]); half <- res / 2
  tmpl <- rast(nrows = length(lats), ncols = length(lons),
               ext = ext(min(lons) - half, max(lons) + half, min(lats) - half, max(lats) + half),
               crs = "EPSG:4326")
  b <- ph_borders(); b$region <- b[[PH_FIELD]]
  regs <- sort(unique(b$region))
  cov <- vapply(regs, function(rg) {
    r <- rasterize(aggregate(vect(b[b$region == rg, ])), tmpl, cover = TRUE, background = 0)
    m <- as.matrix(r, wide = TRUE); m <- m[nrow(m):1, , drop = FALSE]
    v <- as.vector(m); v[is.na(v)] <- 0; v
  }, numeric(length(lons) * length(lats)))
  region <- regs[max.col(cov, ties.method = "first")]
  region[rowSums(cov) <= 0] <- NA
  saveRDS(list(key = key, region = region), f)
  region
}

# -- event fields on their grids: wind (model footprint) and rain (IMERG) ---------
event_wind_field <- function(trk) {
  storml <- readRDS(WIND_RDS)
  if (!trk$sid %in% names(storml)) stop(sprintf("%s (%s) not in %s", trk$label, trk$sid, WIND_RDS))
  g <- make_grid(WIND_GRID)
  v <- numeric(g$nlat * g$nlon)
  v[storml[[trk$sid]]$idx] <- storml[[trk$sid]]$fp
  data.table(lon = g$lon, lat = g$lat, value = v,
             region = assign_regions(g$lons, g$lats, "wind"), res = g$res)
}

bt_read <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- fread(BT_RAIN)
      cache[, date := as.POSIXct(date, tz = "UTC")]
    }
    cache
  }
})

event_rain_field <- function(trk) {
  cache <- file.path(DATA_DIR, sprintf("event_%s_rain24_%dkm.rds", trk$tag, RAIN_RADIUS_KM))
  G <- readRDS(RAIN_GRID_RDS)
  cell_lat <- rep(G$lat, times = G$nlon)
  cell_lon <- rep(G$lon, each  = G$nlat)
  if (!file.exists(cache) || isTRUE(OVERWRITE_DATA)) {
    bt <- bt_read()[id == trk$sid]
    if (!nrow(bt)) stop(sprintf("%s (%s) not in %s", trk$label, trk$sid, BT_RAIN))
    bt <- unique(bt, by = "date"); setkey(bt, date)
    tl   <- seq(min(bt$date), max(bt$date), by = "30 min")   # gaps = no rain read
    n24  <- 48L
    ring <- vector("list", n24); roll <- numeric(length(cell_lat)); mx <- roll; pos <- 1L
    for (j in seq_along(tl)) {
      r  <- bt[.(tl[j]), nomatch = 0L]
      mm <- numeric(length(cell_lat))
      if (nrow(r) && file.exists(r$file[1])) {
        nc <- ncdf4::nc_open(r$file[1]); p <- ncdf4::ncvar_get(nc, "precipitation"); ncdf4::nc_close(nc)
        p <- as.vector(p); p[is.na(p) | p < 0] <- 0
        p[haversine(r$lat[1], r$lon[1], cell_lat, cell_lon) > RAIN_RADIUS_KM] <- 0
        mm <- p * 0.5                                           # mm/h over 30 min
      }
      if (!is.null(ring[[pos]])) roll <- roll - ring[[pos]]
      ring[[pos]] <- mm; roll <- roll + mm; pos <- pos %% n24 + 1L
      mx <- pmax(mx, roll)
    }
    saveRDS(mx, cache)
  }
  cached <- readRDS(cache)
  if (is.data.frame(cached)) cached <- cached$rain24      # cache written by the first E3 version
  stopifnot(length(cached) == length(cell_lat))
  data.table(lon = cell_lon, lat = cell_lat, value = as.numeric(cached),
             region = assign_regions(G$lon, G$lat, "rain"), res = abs(G$lon[2] - G$lon[1]))
}

# -- one value per region -----------------------------------------------------------
# source "event": this storm only, from its field; stat = "max" (as the panel)
#                 or a quantile in (0, 1) over the region's grid cells, e.g. 0.9
# source "panel": the panel's region-month value (all storms of the month)
region_values <- function(kind, trk) {
  if (EVENT$region_source == "panel") {
    m <- region_month(if (kind == "wind") PANEL_WIND else PANEL_RAIN,
                      if (kind == "wind") "wind_max" else RAIN_VAR)
    attr(m, "how") <- sprintf("Region-month value of the panel, all storms of %s", month_lab())
    return(m)
  }
  f <- if (kind == "wind") event_wind_field(trk) else event_rain_field(trk)
  st <- EVENT$region_stat
  agg <- f[!is.na(region), .(value = if (identical(st, "max")) max(value)
                                     else unname(quantile(value, st))), by = region]
  m <- merge(ph_regions(), as.data.frame(agg), by = "region", all.x = TRUE)
  m$value[is.na(m$value)] <- 0
  attr(m, "how") <- if (identical(st, "max")) sprintf("%s only: highest grid cell of each region", storm_title())
                    else sprintf("%s only: %.0fth percentile of the region's grid cells", storm_title(), 100 * st)
  m
}

# -- event field as polygons inside the borders --------------------------------------
field_sf <- function(f) {
  inside <- f[!is.na(region)]
  inside[, value := na0(value)]
  cells_sf(inside[, .(lon, lat, value)], inside$res[1],
           clip_to = if (isTRUE(EVENT$clip)) ph_borders() else NULL)
}


# =============================================================================
# Month figures (M scripts)
# =============================================================================

month_lab_m <- function(mo = MONTH) sprintf("%s %d", month.name[mo$month], mo$year)
month_tag   <- function(mo = MONTH) sprintf("%d%02d", mo$year, mo$month)

#' Storms of the month, as assigned in the wind panel (month of each storm's
#' peak), keeping those whose regional peak wind reached MONTH$min_wind.
#' MONTH$sids overrides the selection.
month_storms <- function(mo = MONTH) {
  if (!is.null(mo$sids)) return(mo$sids)
  sd <- fread(STORM_CSV)[year == mo$year & month == mo$month]
  sd <- sd[, .(wmax = max(wind_max)), by = id][wmax >= mo$min_wind][order(-wmax)]
  if (!nrow(sd)) stop(sprintf("No storm reaching %.1f m/s in %s (STORM_CSV)", mo$min_wind, month_lab_m(mo)))
  sd$id
}

storm_track <- function(sid) event_track(list(sid = sid, name = "", season = 0L))

#' Rain field of the month as stored by rain stage B (monthly grid, all storms
#' of the calendar month): THR-window maximum on the IMERG grid.
month_rain_field <- function(mo = MONTH, window = 24) {
  f <- file.path(RAIN_MGRID, sprintf("precip_%d-%02d.rds", mo$year, mo$month))
  if (!file.exists(f)) stop("Monthly rain grid not found: ", f)
  e <- readRDS(f)
  G <- readRDS(RAIN_GRID_RDS)
  v <- numeric(G$nlat * G$nlon)
  v[e$idx] <- e$max[[as.character(window)]]
  data.table(lon = rep(G$lon, each = G$nlat), lat = rep(G$lat, times = G$nlon), value = v,
             region = assign_regions(G$lon, G$lat, "rain"), res = abs(G$lon[2] - G$lon[1]))
}

#' Fields of several storms as one sf, with a storm label for facets
storms_sf <- function(trks, field_fun) {
  do.call(rbind, lapply(trks, function(t) {
    x <- field_sf(field_fun(t)); x$storm <- t$label; x
  }))
}
tracks_sf <- function(trks) {
  do.call(rbind, lapply(trks, function(t) { x <- t$line; x$storm <- t$label; x }))
}
tracks_layer_all <- function(trks) {
  if (!isTRUE(TRACK_STYLE$show)) return(NULL)
  geom_sf(data = tracks_sf(trks), colour = TRACK_STYLE$colour, linetype = TRACK_STYLE$linetype,
          linewidth = TRACK_STYLE$linewidth, inherit.aes = FALSE)
}

# -- generic map builders used by the M scripts ------------------------------------
field_map <- function(data, version, sc, unit, title, subtitle, trk_layer, facet = FALSE, ext) {
  p <- ggplot() +
    geom_sf(data = data, aes(fill = value), colour = NA) +
    geom_sf(data = ph_borders(), fill = NA, colour = border_colour(version), linewidth = 0.15) +
    trk_layer +
    continuous_scale(version, sc, unit) +
    coord_sf(xlim = ext$x, ylim = ext$y, expand = FALSE) +
    labs(x = NULL, y = NULL, title = ttl(title), subtitle = ttl(subtitle)) +
    theme_fig() + legend_bar()
  if (facet) p <- p + facet_wrap(~ storm) + theme(axis.text = element_text(size = 6))
  p
}

region_map <- function(m, version, sc, unit, title, subtitle, trk_layer, ext, classes = NULL) {
  if (is.null(classes)) {
    m$fillv <- na0(m$value); fill <- aes(fill = fillv)
    scl <- continuous_scale(version, sc, unit); leg <- legend_bar()
  } else {
    m$cls <- to_class(m$value, classes); fill <- aes(fill = cls)
    keep <- if (isTRUE(LEGEND$show_none)) levels(m$cls) else setdiff(levels(m$cls), "None")
    scl <- scale_fill_manual(values = class_colours(version, classes, sc$palette, sc$direction),
                             labels = class_legend(classes, unit), breaks = keep,
                             drop = FALSE, name = NULL)
    leg <- legend_keys()
  }
  ggplot(m) +
    geom_sf(fill, colour = border_colour(version), linewidth = 0.2) +
    trk_layer + scl +
    coord_sf(xlim = ext$x, ylim = ext$y, expand = FALSE) +
    labs(x = NULL, y = NULL, title = ttl(title), subtitle = ttl(subtitle)) +
    theme_fig() + leg
}

# -- rain-side storm positions near the Philippines -------------------------------
#' 30-min positions (rain pipeline track) within `radius_km` of the Philippines,
#' i.e. the positions whose rain disk reaches Philippine land. Cached.
near_positions <- function(radius_km = RAIN_RADIUS_KM) {
  f <- file.path(DATA_DIR, sprintf("rain_positions_near_ph_%dkm.rds", radius_km))
  if (file.exists(f) && !isTRUE(OVERWRITE_DATA)) return(readRDS(f))
  bt <- fread(BT_RAIN, select = c("id", "date", "lat", "lon"))
  bt[, date := as.POSIXct(date, tz = "UTC")]
  bt <- unique(bt, by = c("id", "date"))
  land <- st_union(st_make_valid(ph_borders()))
  pts  <- st_as_sf(bt, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  bt <- bt[lengths(st_is_within_distance(pts, land, dist = radius_km * 1000)) > 0]
  saveRDS(bt, f)
  bt
}

#' Storms whose rain disk reaches the Philippines in a calendar month, as in the
#' rain pipeline: positions in the month, plus the last 24 h of the previous
#' month (rolling 24-h windows ending in the month reach back into it).
month_rain_storms <- function(bt, year, month) {
  s <- as.POSIXct(sprintf("%d-%02d-01", year, month), tz = "UTC")
  e <- seq(s, by = "1 month", length.out = 2)[2]
  bt[date >= s - 24 * 3600 & date < e]
}

# -- several ggplots side by side (patchwork if installed, otherwise gtable) ----------
combine_row <- function(plots) {
  if (requireNamespace("patchwork", quietly = TRUE)) return(patchwork::wrap_plots(plots, nrow = 1))
  do.call(cbind, c(lapply(plots, ggplotGrob), size = "max"))
}

# -- wind vs rain in one region-month: which hazard is strong ----------------------
#' "Both", "Wind only", "Rain only" (strong = at least AGREE$wind / AGREE$rain),
#' "Neither strong" (some storm wind or rain, below both), "Not affected"
agreement_class <- function(wind, rain, thr = AGREE) {
  hw <- wind >= thr$wind; hr <- rain >= thr$rain
  out <- ifelse(hw & hr, "Both", ifelse(hw, "Wind only", ifelse(hr, "Rain only",
         ifelse(wind > 0 | rain > 0, "Neither strong", "Not affected"))))
  factor(out, levels = c("Not affected", "Neither strong", "Wind only", "Rain only", "Both"))
}
agreement_colours <- function(version) {
  if (version == "colour")
    c(`Not affected` = "white", `Neither strong` = "grey85", `Wind only` = "#e1563a",
      `Rain only` = "#3b7fb0", Both = "#3f1f5c")
  else
    c(`Not affected` = "white", `Neither strong` = "grey90", `Wind only` = "grey65",
      `Rain only` = "grey40", Both = "black")
}

#' Wind and rain panel values of one month, by region, with classes
month_both <- function(mo) {
  wm <- region_month(PANEL_WIND, "wind_max", ev = mo)
  rv <- region_month(PANEL_RAIN, RAIN_VAR,   ev = mo)
  m  <- wm[, "region"]
  m$wind <- wm$value
  m$rain <- rv$value[match(m$region, rv$region)]
  m$rain[is.na(m$rain)] <- 0
  m$wind_cls <- to_class(m$wind, WIND_CLASSES)
  m$rain_cls <- to_class(m$rain, RAIN_CLASSES)
  m$agree    <- agreement_class(m$wind, m$rain)
  m
}

# =============================================================================
# Seasonal bars by island group (F5, F6)
# =============================================================================

#' Island group of each region (ISLAND_GROUPS in the runner); warns on regions
#' that are not listed
island_group <- function(region) {
  map <- rbindlist(lapply(names(ISLAND_GROUPS), function(g) data.table(region = ISLAND_GROUPS[[g]], group = g)))
  out <- map$group[match(region, map$region)]
  miss <- unique(region[is.na(out)])
  if (length(miss)) warning("Regions in no island group: ", paste(miss, collapse = ", "))
  factor(out, levels = names(ISLAND_GROUPS))
}

#' Classes for the seasonal bars: optional "Below" class (value > 0 under the
#' first break), then the classes; NA when not treated
season_class <- function(x, cl, below_label = NULL) {
  lab <- as.character(cut(x, c(cl$breaks, Inf), cl$labels, right = FALSE))
  if (!is.null(below_label)) lab[is.na(lab) & !is.na(x) & x > 0] <- below_label
  factor(lab, levels = c(below_label, cl$labels))
}

#' Average frequency per calendar month and island group, by class.
#' unit "group":  per island group and month, the class of its strongest region
#'                (highest regional value); value = share of years with that class
#' unit "region": average number of the group's regions in each class per month
#' unit "region_mean": the same divided by the number of regions in the group:
#'                average frequency per region (region-months in the class per
#'                region and year); each region-month counted once, in its class
season_freq <- function(panel_file, var, cl, below_label = NULL, unit = SEASON$unit) {
  p <- fread(panel_file)[year %in% FY:LY, .(region, year, month, value = get(var))]
  p[, group := island_group(region)]
  p <- p[!is.na(group)]
  n_years <- LY - FY + 1
  n_reg   <- p[, .(n_reg = uniqueN(region)), by = group]
  if (unit == "group") p <- p[, .(value = max(value)), by = .(group, year, month)]
  p[, cls := season_class(value, cl, below_label)]
  f <- p[!is.na(cls), .N, by = .(group, month, cls)]
  f <- f[CJ(group = factor(names(ISLAND_GROUPS), levels = names(ISLAND_GROUPS)), month = 1:12,
            cls = factor(levels(p$cls), levels = levels(p$cls))), on = .(group, month, cls)]
  f[is.na(N), N := 0L]
  f[, freq := if (unit == "group" && SEASON$y == "years") N else N / n_years]
  if (unit == "region_mean") {
    f <- merge(f, n_reg, by = "group"); f[, freq := freq / n_reg]
    if (!isTRUE(SEASON$per_year)) f[, freq := freq * n_years]   # total over FY..LY
  }
  f[]
}

season_colours <- function(version, cl, sc, below_label = NULL) {
  k <- length(cl$labels)
  cols <- if (version == "colour")
    viridisLite::viridis(k + 2, option = sc$palette, direction = sc$direction)[2:(k + 1)]
  else grey.colors(k, start = 0.6, end = 0.05)
  c(if (!is.null(below_label)) setNames(if (version == "colour") "grey75" else "grey88", below_label),
    setNames(cols, cl$labels))
}

season_bars <- function(f, version, cl, sc, below_label = NULL) {
  n_years <- LY - FY + 1
  ylab <- if (SEASON$unit == "storms") "Storms per year (average)"
          else if (SEASON$unit == "region_mean") region_mean_label()
          else if (SEASON$unit == "region") "Regions per month (average)"
          else if (SEASON$y == "years") sprintf("Number of years (out of %d)", n_years)
          else sprintf("Percent of years (%d-%d)", FY, LY)
  ggplot(f, aes(month_abb(month), freq, fill = cls)) +
    geom_col(width = 0.75, colour = if (version == "grey") "grey30" else NA, linewidth = 0.15) +
    facet_wrap(~ group, nrow = 1) +
    scale_fill_manual(values = season_colours(version, cl, sc, below_label), name = NULL, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)),
                       labels = if (SEASON$unit == "group" && SEASON$y == "percent") scales::percent else waiver(),
                       breaks = if (SEASON$unit == "group" && SEASON$y == "years")
                         function(l) seq(0, ceiling(l[2]), by = max(1, round(ceiling(l[2]) / 5))) else waiver()) +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 7),
          panel.spacing.x = unit(SEASON$panel_gap, "lines"))
}
region_mean_label <- function() {
  if (isTRUE(SEASON$per_year)) "Events per region and year (average)" else "Events per region (average)"
}
region_mean_desc <- function() {
  if (isTRUE(SEASON$per_year))
    "average number of events per region and year: region-months in each class in that calendar month, per region of the island group and per year"
  else sprintf("average number of events per region over %d-%d: region-months in each class in that calendar month, per region of the island group", FY, LY)
}
month_abb <- function(m) factor(month.abb[m], levels = month.abb)


# -- storm counts: each storm counted once per island group, in its class ----------
#' Classes of a storm x island group table (value = the storm's peak in the
#' group), counted per calendar month and averaged over the years: storms per year.
count_storm_classes <- function(g, cl, below_label = NULL) {
  n_years <- LY - FY + 1
  g[, cls := season_class(value, cl, below_label)]
  f <- g[!is.na(cls), .N, by = .(group, month, cls)]
  f <- f[CJ(group = factor(names(ISLAND_GROUPS), levels = names(ISLAND_GROUPS)), month = 1:12,
            cls = factor(levels(g$cls), levels = levels(g$cls))), on = .(group, month, cls)]
  f[is.na(N), N := 0L]
  f[, freq := N / n_years]
  f[]
}

#' Wind: storm x island group peak wind from the wind stage (storm x region
#' table); month = month the wind panel assigns the storm to
storm_group_wind <- function() {
  sd <- fread(STORM_CSV)[year %in% FY:LY]
  zr <- unique(fread(PANEL_WIND, select = c("zid", "region")))
  sd <- merge(sd, zr, by = "zid")
  sd[, group := island_group(region)]
  sd[!is.na(group), .(value = max(wind_max), month = month[1], year = year[1]), by = .(id, group)]
}

#' Rain: storm x island group maximum 24-h rainfall, storm by storm from IMERG
#' (RAIN_RADIUS_KM around that storm only; as E3). Month: the wind panel's month
#' for the storm if it has one, otherwise the month of its closest approach.
#' Slow the first time (every storm's IMERG frames are read); cached after.
storm_group_rain <- function() {
  f <- file.path(DATA_DIR, sprintf("storm_group_rain_%dkm.rds", RAIN_RADIUS_KM))
  if (file.exists(f) && !isTRUE(OVERWRITE_DATA)) return(readRDS(f))
  near <- near_positions()
  ids  <- unique(near$id)
  wm   <- unique(fread(STORM_CSV)[, .(id, year, month)], by = "id")
  cat(sprintf("Rain storm by storm: %d storms (first run reads their IMERG frames)\n", length(ids)))
  out <- rbindlist(lapply(seq_along(ids), function(k) {
    sid <- ids[k]
    if (k %% 10 == 0) cat(sprintf("  %d / %d\n", k, length(ids)))
    fld <- tryCatch(event_rain_field(storm_track(sid)), error = function(e) NULL)
    if (is.null(fld)) return(NULL)
    r <- fld[!is.na(region), .(value = max(value)), by = region]
    r[, group := island_group(region)]
    r <- r[!is.na(group), .(value = max(value)), by = group]
    if (sid %in% wm$id) { yr <- wm[id == sid, year]; mo <- wm[id == sid, month] }
    else { d <- near[id == sid, date][ceiling(near[id == sid, .N] / 2)]
           yr <- as.integer(format(d, "%Y")); mo <- as.integer(format(d, "%m")) }
    r[, `:=`(id = sid, year = yr, month = mo)]
  }))
  out <- out[year %in% FY:LY]
  saveRDS(out, f)
  out
}

# =============================================================================
# Wind x rain classes of the same region-month (F8)
# =============================================================================

#' Classes with an explicit "None" (no storm / no TC rain) and an optional
#' low class (value > 0 under the first break)
cross_class <- function(x, cl, below_label) {
  br  <- cl$breaks
  if (!is.finite(br[length(br)])) br <- br[-length(br)]      # accept breaks ending in Inf
  lab <- as.character(cut(x, c(br, Inf), cl$labels, right = FALSE))
  lab[is.na(lab) & !is.na(x) & x > 0] <- below_label
  lab[is.na(x) | x <= 0] <- "None"
  factor(lab, levels = c("None", below_label, cl$labels))
}

#' Region-month panel with both hazards and their classes (classes from `cs`)
cross_panel <- function(cs = CROSS) {
  w <- fread(PANEL_WIND)[year %in% FY:LY, .(zid, year, month, wind = wind_max)]
  r <- fread(PANEL_RAIN)[year %in% FY:LY, .(zid, year, month, rain = get(RAIN_VAR))]
  d <- merge(w, r, by = c("zid", "year", "month"), all = TRUE)
  d[is.na(wind), wind := 0]; d[is.na(rain), rain := 0]
  d[, `:=`(wcls = cross_class(wind, cs$wind, cs$wind_below),
           rcls = cross_class(rain, cs$rain, cs$rain_below))]
  d[]
}

#' Counts of a wind-class x rain-class table, with every combination
cross_counts <- function(d) {
  ct <- d[, .N, by = .(wcls, rcls)][CJ(wcls = factor(levels(d$wcls), levels = levels(d$wcls)),
                                       rcls = factor(levels(d$rcls), levels = levels(d$rcls))),
                                    on = .(wcls, rcls)]
  ct[is.na(N), N := 0L]
  ct[]
}

#' booktabs LaTeX table of counts (rows: wind classes, columns: rain classes)
cross_tex <- function(ct, caption, label, notes) {
  wl <- levels(ct$wcls); rl <- levels(ct$rcls)
  f  <- function(x) format(x, big.mark = ",")
  rows <- vapply(wl, function(w) paste0(w, " & ",
                 paste(vapply(rl, function(r) f(ct[wcls == w & rcls == r, N]), ""), collapse = " & "),
                 " & ", f(ct[wcls == w, sum(N)]), " \\\\"), "")
  c("\\begin{table}[!htbp]", "\\centering", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    "\\small", sprintf("\\begin{tabular}{l%sc}", strrep("c", length(rl))), "\\toprule",
    sprintf(" & \\multicolumn{%d}{c}{Rain class} & \\\\", length(rl)),
    sprintf("\\cmidrule(lr){2-%d}", length(rl) + 1),
    paste0("Wind class & ", paste(rl, collapse = " & "), " & Total \\\\"), "\\midrule", rows, "\\midrule",
    paste0("Total & ", paste(vapply(rl, function(r) f(ct[rcls == r, sum(N)]), ""), collapse = " & "),
           " & ", f(sum(ct$N)), " \\\\"),
    "\\bottomrule", "\\end{tabular}", "", "\\medskip",
    "\\begin{minipage}{0.95\\linewidth}\\footnotesize", paste("\\textit{Notes:}", notes),
    "\\end{minipage}", "\\end{table}")
}

class_note <- function(cl, below, unit, what) {
  br <- cl$breaks; if (!is.finite(br[length(br)])) br <- br[-length(br)]
  b  <- c(br, Inf)
  rng <- vapply(seq_along(cl$labels), function(i)
    if (is.finite(b[i + 1])) sprintf("%s %g-%g", cl$labels[i], b[i], b[i + 1])
    else sprintf("%s %g or more", cl$labels[i], b[i]), "")
  sprintf("%s classes (%s): %s; %s: above 0 and under %g; None: no %s.", what, unit,
          paste(rng, collapse = ", "), below, br[1], tolower(what))
}

cross_colours <- function(version, cl, sc, below_label) {
  k <- length(cl$labels)
  cols <- if (version == "colour")
    viridisLite::viridis(k + 2, option = sc$palette, direction = sc$direction)[2:(k + 1)]
  else grey.colors(k, start = 0.6, end = 0.05)
  c(None = "white", setNames(if (version == "colour") "grey80" else "grey90", below_label),
    setNames(cols, cl$labels))
}
