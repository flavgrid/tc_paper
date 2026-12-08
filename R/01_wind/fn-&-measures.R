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


.thr_key <- function(x) sprintf("%.4g", as.numeric(x))

# returns the storms list output, cells, and footprint (+ exposure)
storm_cells <- function(sid, THR, indices) {
  e <- indices[[sid]]
  data.table(cell = e$idx,
             fp   = e$fp,
             edi  = e$edi[[.thr_key(THR)]])
}

# Takes one shapefile as inputs and associate each cell to a region
# The cell is assigned to the region that cover the max of it cell
# AI-generated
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

# Divide the country into regions
# feed make_zones with region$path, region$field
make_zones <- function(path, field, template, GRID_DIM) {
  s <- sf::st_read(path, quiet = TRUE)
  s <- sf::st_make_valid(s)
  s$zid <- as.integer(factor(s[[field]]))
  
  mat <- flip_mat(rasterize_maxcover(s, template))
  stopifnot(identical(dim(mat), GRID_DIM))
  
  list(mat    = mat,
       lookup = unique(data.table(zid = s$zid, region = s[[field]]))[order(zid)])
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
