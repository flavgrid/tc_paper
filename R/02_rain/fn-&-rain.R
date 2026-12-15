# ---------------------------------------------------------------------------
# -- measures ---------------------------------------------------------------
# ---------------------------------------------------------------------------
DEG2RAD      <- pi / 180
R_EARTH_KM   <- 6371.0    # Earth's mean radius [km]

capitalize <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))

# Function for C_wind_measures.R
cal_make <- function(nfy, nly, nfp, nlp, idp){
  
  # Sample Period #
  #nfy     # First Year of Data Set #
  #nfq        # First period of Data Set #
  #nfm        # First month in data set #
  #nly    # Last Year of Data Set #
  #nlq       # Last period of Data Set #
  #nlm       # Last Month in Data Set #
  #idp <- month = 1 quarter = 2
  
  
  if(idp == 1){
    nper =12
    dnobs_m <- nper*(nly-nfy-1)+nlp+(nper+1-nfp)
    calvec_m <- seq(nfy+(nfp-1)/nper, nly+(nlp-1)/nper, 1/nper)
    caldsm <- matrix(0, dnobs_m, 2)
    yr = nfy
    mt = nfp-1
    for(i in 1:dnobs_m){
      mt = mt+1
      if(mt>12){
        mt = 1
        yr = yr+1
      }
      caldsm[i,1]= yr
      caldsm[i,2] = mt
    }
    return(list(caldsm = caldsm, dnobs_m = dnobs_m, calvec_m = calvec_m))
  }
  
  if(idp == 2){
    nper = 4
    dnobs_q <- nper*(nly-nfy-1)+nlp+(nper+1-nfp)
    calvec_q <- seq(nfy+(nfp-1)/nper, nly+(nlp-1)/nper, 1/nper)
    
    caldsq <- matrix(0, dnobs_q, 2)
    yr = nfy
    qt = nfp-1
    for(i in 1:dnobs_q){
      qt = qt+1
      if(qt>4){
        qt = 1
        yr = yr+1
      }
      caldsq[i,1]= yr
      caldsq[i,2] = qt
    }
    return(list(caldsq = caldsq, dnobs_q = dnobs_q, calvec_q = calvec_q))
  }
}

flip_mat <- function(r) { m <- as.matrix(r, wide = TRUE); m[nrow(m):1, , drop = FALSE] }

rasterize_maxcover <- function(s, template) {
  zs  <- sort(unique(s$zid))
  cov <- vapply(zs, function(z) {
    r <- terra::rasterize(terra::vect(s[s$zid == z, ]), template,
                          cover = TRUE, background = 0)
    v <- terra::values(r)[, 1]
    v[is.na(v)] <- 0
    v
  }, numeric(terra::ncell(template)))
  
  best <- max.col(cov, ties.method = "first")
  zid  <- zs[best]
  zid[rowSums(cov) <= 0] <- NA_integer_        # cells no polygon covers at all
  
  out <- template
  terra::values(out) <- zid
  out
}

make_zones <- function(path, field, template, GRID_DIM) {
  s <- sf::st_read(path, quiet = TRUE)
  s <- sf::st_make_valid(s)
  s$zid <- as.integer(factor(s[[field]]))
  
  mat <- flip_mat(rasterize_maxcover(s, template))
  stopifnot(identical(dim(mat), GRID_DIM))
  
  list(mat    = mat,
       lookup = unique(data.table(zid = s$zid, region = s[[field]]))[order(zid)])
}

rain_cells <- function(e) {
  dt <- data.table(cell = e$idx, accum = e$accum)
  for (w in RAIN_WINDOWS) {
    k <- as.character(w)
    dt[[sprintf("max%02d", w)]] <- e$max[[k]]
    dt[[sprintf("day%02d", w)]] <- e$day_max[[k]]
  }
  dt[]
}

resolve_scale <- function(scale) {
  if (is.character(scale) && length(scale) == 1L) {
    if (!scale %in% names(CAT_SCALES))
      stop("Unknown scale: ", scale,
           ". Use one of: ", paste(names(CAT_SCALES), collapse = ", "),
           ", or supply list(breaks = ..., labels = ...).")
    scale <- CAT_SCALES[[scale]]
  }
  stopifnot(is.list(scale),
            all(c("breaks", "labels") %in% names(scale)),
            length(scale$labels) == length(scale$breaks) - 1L,
            !is.unsorted(scale$breaks))
  scale
}

#' Haversine distance from one point to every cell in a grid
haversine_grid <- function(tc_lat, tc_lon, lat_grid, lon_grid) {
  dlat <- (lat_grid - tc_lat) * DEG2RAD
  dlon <- (lon_grid - tc_lon) * DEG2RAD
  tc_lat_r   <- tc_lat * DEG2RAD
  lat_grid_r <- lat_grid * DEG2RAD
  
  a <- sin(dlat / 2)^2 + cos(tc_lat_r) * cos(lat_grid_r) * sin(dlon / 2)^2
  R_EARTH_KM * 2 * atan2(sqrt(a), sqrt(1 - a))
}

# ---------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# POP functions
# ----------------------------------------------------------------------------
align_weight <- function(path, res) {
  r <- terra::crop(terra::rast(path), terra::ext(template))
  r <- terra::aggregate(r, fact = round(res / terra::res(r)[1]),
                        fun = "sum", na.rm = TRUE)
  m <- flip_mat(terra::resample(r, template, method = "sum"))
  m[is.na(m) | m < 0] <- 0
  m
}

get_pop <- function(yr, POP_TMPL, res) {
  if (!yr %in% TIME_VAR$POP)
    stop("No population raster for year ", yr,
         ". Available epochs: ", paste(TIME_VAR$POP, collapse = ", "))
  align_weight(sprintf(POP_TMPL, as.integer(yr)), res)
}

# ----------------------------------------------------------------------------
# HUB functions
# ----------------------------------------------------------------------------

# HUBS and HUB_DECAY_KM are set in run_all_wind.R 
build_hub_weight <- function(hubs, decay_km, lat_grid, lon_grid) {
  w <- matrix(0, nrow(lat_grid), ncol(lat_grid))
  for (i in seq_len(nrow(hubs)))
    w <- w + exp(-haversine_grid(hubs$lat[i], hubs$lon[i], lat_grid, lon_grid) / decay_km)
  w
}
# ----------------------------------------------------------------------------
# WEIGHT Functions
# ----------------------------------------------------------------------------

#Compute the weighted matrix to apply norm_weights on
weight_matrix <- function(label, yr, res, lat_grid, lon_grid, out) {
  if (!label %in% WEIGHT_LABELS)
    stop("unknown weight label: ", label,
         ". Should be one of: ", paste(WEIGHT_LABELS, collapse = ", "))
  wr <- list()
  if (label == "AREA"){
    wr[["AREA"]] <- matrix(1, GRID_DIM[1], GRID_DIM[2])
    if(FLOOD_IN){
      wr[["AREA_fl"]] <- wr[["AREA"]] * fl
      wr[["AREA_fl"]][is.na(wr[["AREA_fl"]])] <- 0
    }
  }      
  else if (label == "POP"){
    wr[["POP"]] <- get_pop(yr, POP_TMPL, res)
    if(FLOOD_IN){
      pop_src <- crop(rast(sprintf(POP_TMPL, as.integer(yr))), ext(out))
      fl_src  <- resample(out > 0, pop_src, method = "bilinear")
      pf      <- aggregate(pop_src * fl_src, fact = round(G$res / res(pop_src)[1]), fun = "sum") # 30 arcs to 0.1°
      m <- flip_mat(resample(pf, template, method = "sum"))
      m[is.na(m) | m < 0] <- 0
      wr[["POP_fl"]] <- m
    }
  }  
  else if (label == "HUB"){
    wr[["HUB"]] <- build_hub_weight(HUBS, HUB_DECAY_KM, lat_grid, lon_grid)
    if(FLOOD_IN){
      wr[["HUB_fl"]] <- wr[["HUB"]] * fl
      wr[["HUB_fl"]][is.na(wr[["HUB_fl"]])] <- 0
    }
  }
  return(wr)
}

# Normalize weights to sum to 1 by region
normalize_weights <- function(w_mat, zones){
  z_mat <- zones$mat
  z_id <- zones$lookup$zid 
  stopifnot(identical(dim(w_mat), dim(z_mat)))
  
  for(z in z_id){
    cell_id <- which(z_mat == z)
    reg_tot <- sum(w_mat[cell_id]) # must ensure 0's and no NAs in the file
    if (reg_tot > 0) {
      w_mat[cell_id] <- w_mat[cell_id] / reg_tot
    } else {
      warning("zero weight total in zone ", z, call. = FALSE)
    }
  }
  return(w_mat)
}

#Rewrite the normalize matrix into a data.table
weights_table <- function(w_mat, zones) {
  cells <- which(!is.na(zones$mat))
  dt <- data.table(cell = cells,
                   zid  = as.integer(zones$mat[cells]),
                   w    = w_mat[cells])
  setkey(dt, cell)
  dt
}

weights_for <- function(label, yr, 
                        TIME_VAR, # list with time varying weights 
                        wt # weight matrix output from weights_table
                        ) {   
  eps <- TIME_VAR[[label]]
  if (is.null(eps)) wt[[label]]
  else wt[[label]][[as.character(eps[which.min(abs(yr - eps))])]]
}


mk_family <- function(name, label, family, joint = FALSE, eligible = TRUE)
  data.table(name = name, label = label, family = family,
             joint = joint, eligible = eligible)



# -----------------------------------------------------------------------------
# Input fingerprints, so the monthly caches of B and D are rebuilt only for
# the months whose inputs changed (new tracks, Late -> Final IMERG files).
# -----------------------------------------------------------------------------
file_md5 <- function(f) if (file.exists(f)) unname(tools::md5sum(f)) else "none"

#' One tag per month ("YYYY-MM") summarising which IMERG run each file of the
#' month comes from (from data/raw/imerg_manifest.csv). Months downloaded
#' before the manifest existed get "legacy".
imerg_month_tags <- function(manifest = IMERG_MANIFEST) {
  if (!file.exists(manifest)) return(data.table(ym = character(), imerg_tag = character()))
  m <- fread(manifest, colClasses = "character")
  m <- m[, .SD[.N], by = file]
  m[, ym := paste0(substr(file, 7, 10), "-", substr(file, 11, 12))]
  m[, .(imerg_tag = digest_chr(paste(sort(paste(file, run, bytes)), collapse = ";"))), by = ym]
}

digest_chr <- function(x) {
  f <- tempfile(); on.exit(unlink(f))
  writeLines(x, f); unname(tools::md5sum(f))
}

#' Read / write the per-month fingerprint table of a cache folder.
read_month_inputs <- function(dir) {
  f <- file.path(dir, "_month_inputs.csv")
  if (file.exists(f)) fread(f, colClasses = "character") else
    data.table(ym = character(), fingerprint = character())
}
write_month_inputs <- function(dir, ym_new, fingerprint) {
  d <- read_month_inputs(dir)
  d <- rbind(d[!d$ym %in% ym_new], data.table(ym = ym_new, fingerprint = fingerprint))
  fwrite(d[order(ym)], file.path(dir, "_month_inputs.csv"))
}
