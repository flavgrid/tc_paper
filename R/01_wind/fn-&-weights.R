# ============================================================================
# C_wind_measures.R
# ============================================================================

# ----------------------------------------------------------------------------
# POP functions
# ----------------------------------------------------------------------------
align_weight <- function(path) {
  r <- terra::crop(terra::rast(path), terra::ext(template))
  r <- terra::aggregate(r, fact = round(GRID_SPEC$res / terra::res(r)[1]),
                        fun = "sum", na.rm = TRUE)
  m <- flip_mat(terra::resample(r, template, method = "sum"))
  m[is.na(m) | m < 0] <- 0
  m
}

get_pop <- function(yr, POP_TMPL) {
  if (!yr %in% TIME_VAR$POP)
    stop("No population raster for year ", yr,
         ". Available epochs: ", paste(TIME_VAR$POP, collapse = ", "))
  align_weight(sprintf(POP_TMPL, as.integer(yr)))
}

# ----------------------------------------------------------------------------
# HUB functions
# ----------------------------------------------------------------------------

# HUBS and HUB_DECAY_KM are set in run_all_wind.R 
build_hub_weight <- function(grid, hubs, decay_km) {
  w <- matrix(0, nrow(grid$lat_grid), ncol(grid$lat_grid))
  for (i in seq_len(nrow(hubs))) {
    d <- haversine_grid(hubs$lat[i], hubs$lon[i], grid$lat_grid, grid$lon_grid)
    w <- w + exp(-d / decay_km)
  }
  w
}

# ----------------------------------------------------------------------------
# WEIGHT Functions
# ----------------------------------------------------------------------------

#Compute the weighted matrix to apply norm_weights on
weight_matrix <- function(label, yr) {
  if (!label %in% WEIGHT_LABELS)
    stop("unknown weight label: ", label,
         ". Should be one of: ", paste(WEIGHT_LABELS, collapse = ", "))
  
  if (label == "AREA")      matrix(1, GRID_DIM[1], GRID_DIM[2])
  else if (label == "POP")  get_pop(yr, POP_TMPL)
  else if (label == "HUB")  build_hub_weight(grid, HUBS, HUB_DECAY_KM)
}

# Normalize weights to sum to 1 by region
normalize_weights <- function(w_mat, zones){
  z_mat <- zones$mat
  z_id <- zones$lookup$zid 
  stopifnot(identical(dim(w_mat), dim(z_mat)))
  
  for(z in z_id){
    cell_id <- which(z_mat == z)
    reg_tot <- sum(w_mat[cell_id]) # must ensure 0's and no NAs in the file
    if(reg_tot > 0){
      w_mat[cell_id] <- w_mat[cell_id]/reg_tot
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