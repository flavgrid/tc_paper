# =============================================================================
# TC Wind Field — 2D Grid Projection with Translational Asymmetry
# -----------------------------------------------------------------------------
# Projects the 1D radial wind profile onto a lat/lon grid.
# Requires fn-&-wind_model.R loaded first.
#
# Contents:
#   1. Grid creation (from GRID_SPEC)
#   2. Haversine distance and bearing (vectorised)
#   3. Storm heading computation
#   4. Land mask and surface friction factor
#   5. 1D -> 2D projection
# =============================================================================


# -----------------------------------------------------------------------------
# CONSTANTS
# -----------------------------------------------------------------------------

R_EARTH_KM   <- 6371.0    # Earth's mean radius [km]
ASYMM_FACTOR <- 0.55      # Lin & Chavas (2012) translational asymmetry fraction
DEG2RAD      <- pi / 180


# -----------------------------------------------------------------------------
# 1. GRID CREATION
# -----------------------------------------------------------------------------

#' Create a regular lat/lon grid from a spec list
create_grid <- function(spec) {
  stopifnot(is.list(spec),
            all(c("lon_min", "lon_max", "lat_min", "lat_max", "res") %in% names(spec)))

  lons <- seq(spec$lon_min, spec$lon_max, by = spec$res)
  lats <- seq(spec$lat_min, spec$lat_max, by = spec$res)

  lon_grid <- matrix(rep(lons, each = length(lats)),
                     nrow = length(lats), ncol = length(lons))
  lat_grid <- matrix(rep(lats, times = length(lons)),
                     nrow = length(lats), ncol = length(lons))

  list(lons = lons, lats = lats,
       lon_grid = lon_grid, lat_grid = lat_grid, spec = spec)
}

#' terra raster template matching a grid built by create_grid()
#'
#' Cell centres sit on the grid nodes, so the extent is padded by half a cell.
grid_template <- function(spec) {
  half <- spec$res / 2
  terra::rast(
    nrows = length(seq(spec$lat_min, spec$lat_max, by = spec$res)),
    ncols = length(seq(spec$lon_min, spec$lon_max, by = spec$res)),
    ext   = terra::ext(spec$lon_min - half, spec$lon_max + half,
                       spec$lat_min - half, spec$lat_max + half),
    crs   = "EPSG:4326"
  )
}


#' terra returns north-up; the model matrices are south-up (lats ascending).
#' Flip once, in one place.
flip_mat <- function(r) {
  m <- terra::as.matrix(r, wide = TRUE)
  m[nrow(m):1, , drop = FALSE]
}


# -----------------------------------------------------------------------------
# 2. DISTANCE AND BEARING (vectorised for grids)
# -----------------------------------------------------------------------------

#' Haversine distance from one point to every cell in a grid
haversine_grid <- function(tc_lat, tc_lon, lat_grid, lon_grid) {
  dlat <- (lat_grid - tc_lat) * DEG2RAD
  dlon <- (lon_grid - tc_lon) * DEG2RAD
  tc_lat_r   <- tc_lat * DEG2RAD
  lat_grid_r <- lat_grid * DEG2RAD

  a <- sin(dlat / 2)^2 + cos(tc_lat_r) * cos(lat_grid_r) * sin(dlon / 2)^2
  R_EARTH_KM * 2 * atan2(sqrt(a), sqrt(1 - a))
}


#' Bearing from storm centre to every grid cell
bearing_grid <- function(tc_lat, tc_lon, lat_grid, lon_grid) {
  dlon       <- (lon_grid - tc_lon) * DEG2RAD
  tc_lat_r   <- tc_lat * DEG2RAD
  grid_lat_r <- lat_grid * DEG2RAD

  x <- sin(dlon) * cos(grid_lat_r)
  y <- cos(tc_lat_r) * sin(grid_lat_r) - sin(tc_lat_r) * cos(grid_lat_r) * cos(dlon)

  (atan2(x, y) + 2 * pi) %% (2 * pi)
}


#' Bearing between two single points
bearing_point <- function(lat1, lon1, lat2, lon2) {
  dlon  <- (lon2 - lon1) * DEG2RAD
  lat1r <- lat1 * DEG2RAD
  lat2r <- lat2 * DEG2RAD
  x <- sin(dlon) * cos(lat2r)
  y <- cos(lat1r) * sin(lat2r) - sin(lat1r) * cos(lat2r) * cos(dlon)
  (atan2(x, y) + 2 * pi) %% (2 * pi)
}


# -----------------------------------------------------------------------------
# 3. HEADING COMPUTATION
# -----------------------------------------------------------------------------

#' Storm heading at each observation, from track lat/lon
#' Centred differences for interior points, forward/backward at the edges.
compute_headings <- function(lat_vec, lon_vec) {
  n <- length(lat_vec)
  if (n == 1) return(315 * DEG2RAD)

  headings <- numeric(n)
  for (i in seq_len(n)) {
    if (i == 1) {
      headings[i] <- bearing_point(lat_vec[1], lon_vec[1], lat_vec[2], lon_vec[2])
    } else if (i == n) {
      headings[i] <- bearing_point(lat_vec[n - 1], lon_vec[n - 1], lat_vec[n], lon_vec[n])
    } else {
      headings[i] <- bearing_point(lat_vec[i - 1], lon_vec[i - 1],
                                   lat_vec[i + 1], lon_vec[i + 1])
    }
  }
  headings
}


#' Coastline cropped to the region (plotting helper)
get_coastline <- function(spec = GRID_SPEC) {
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  bbox  <- sf::st_bbox(c(xmin = spec$lon_min, xmax = spec$lon_max,
                         ymin = spec$lat_min, ymax = spec$lat_max),
                       crs = sf::st_crs(4326))
  sf::st_crop(world, bbox)
}


# -----------------------------------------------------------------------------
# 4. LAND MASK AND SURFACE FACTOR
# -----------------------------------------------------------------------------

#' Binary land mask for the grid. TRUE = land. ~10 s on first call.
create_land_mask <- function(grid) {
  land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  grid_pts <- sf::st_as_sf(
    data.frame(lon = as.vector(grid$lon_grid), lat = as.vector(grid$lat_grid)),
    coords = c("lon", "lat"), crs = 4326
  )
  on_land <- sf::st_intersects(grid_pts, land, sparse = FALSE)
  matrix(apply(on_land, 1, any),
         nrow = nrow(grid$lat_grid), ncol = ncol(grid$lat_grid))
}


#' Surface friction reduction: 1.0 over ocean, LAND_FRICTION over land.
#' Standard approximation (Vickery et al. 2009, CLIMADA).
create_surface_factor <- function(land_mask, land_friction = 0.8) {
  ifelse(land_mask, land_friction, 1.0)
}


# -----------------------------------------------------------------------------
# 5. PROJECT 1D PROFILE -> 2D GRID (single timestep)
# -----------------------------------------------------------------------------
#   1. Distance from storm centre to each grid cell (Haversine)
#   2. Symmetric wind V_sym(r) interpolated from the 1D profile
#   3. Wavenumber-1 translational asymmetry:
#
#      V(r,theta) = V_sym(r) + 0.55 * V_trans * (V_sym(r)/Vmax) * cos(theta - theta_max)
#
#      theta_max = heading + 90 deg (right of motion, NH). The radial decay
#      factor stops the asymmetry dominating at large radii.

project_to_grid <- function(profile, tc_lat, tc_lon,
                            heading_rad, vtrans_ms, grid,
                            add_asymmetry = TRUE) {

  dist_km <- haversine_grid(tc_lat, tc_lon, grid$lat_grid, grid$lon_grid)

  v_sym <- matrix(
    approx(x = profile$rr_km, y = profile$vv_ms,
           xout = as.vector(dist_km), rule = 2)$y,
    nrow = nrow(dist_km), ncol = ncol(dist_km)
  )
  v_sym[dist_km > profile$R0_km] <- 0

  if (!add_asymmetry || vtrans_ms <= 0) return(pmax(v_sym, 0))

  bear      <- bearing_grid(tc_lat, tc_lon, grid$lat_grid, grid$lon_grid)
  theta_max <- if (tc_lat >= 0) heading_rad + pi / 2 else heading_rad - pi / 2

  Vmax_sym     <- max(v_sym, na.rm = TRUE)
  decay_factor <- if (Vmax_sym > 0) v_sym / Vmax_sym else v_sym * 0

  pmax(v_sym + ASYMM_FACTOR * vtrans_ms * decay_factor * cos(bear - theta_max), 0)
}
