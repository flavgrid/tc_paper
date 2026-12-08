rm(list=ls())
library(terra)
library(sf)
source("config.R")                     # DIR_RAW
FLOOD_DIR <- file.path(DIR_RAW, "flood")
PERIOD <- "100yr"
OVERWRITE <- FALSE

template <- rast(xmin = 113, xmax = 128, ymin = 4, ymax = 23,
                 resolution = 0.01, crs = "EPSG:4326")
files <- list.files(file.path(FLOOD_DIR, paste0(PERIOD, "_unzipped")), pattern = "\\.shp$", full.names = TRUE, recursive = TRUE)


if(!file.exists(file.path(FLOOD_DIR, sprintf("flood_raw_%s.tif", PERIOD))) | OVERWRITE){
    out <- template; values(out) <- 0
    
    for (k in seq_along(files)) {
      t0  <- Sys.time()
      tmp <- st_read(files[k], quiet = TRUE)
      if (nrow(tmp) == 0) { cat(sprintf("  [%2d/%d] %s: EMPTY\n", k, length(files), basename(files[k]))); next }
      
      r <- tryCatch(
        rasterize(vect(tmp), template, field = "Var", fun = "max", background = 0),
        error = function(e) { cat("  FAILED:", basename(files[k]), "-", conditionMessage(e), "\n"); NULL }
      )
      if (!is.null(r)) out <- max(out, r)
      
      cat(sprintf("  [%2d/%d] %-30s %7d poly  %6.1fs\n",
                  k, length(files), basename(files[k]), nrow(tmp),
                  as.numeric(Sys.time() - t0, units = "secs")))
      rm(tmp, r); gc()
    }
    
    writeRaster(out, file.path(FLOOD_DIR, sprintf("flood_raw_%s.tif", PERIOD)), overwrite = TRUE)
}else{
  out <- rast(file.path(FLOOD_DIR, sprintf("flood_raw_%s.tif", PERIOD)))
}

# ---- 2. aggregate to the analysis grid -------------------------------------
GRID_RDS <- file.path(ROOT, "output/rain_field/imerg_grid.RDS")   # written by rain stage B
G   <- readRDS(GRID_RDS)
fact <- round(G$res / res(out)[1])

if(!file.exists(file.path(FLOOD_DIR, sprintf("flood_ext_%s_01deg.tif", PERIOD))) | OVERWRITE){
  fl_ext <- aggregate(out > 0, fact = fact, fun = "mean")
  fl_3   <- aggregate(out == 3, fact = fact, fun = "mean")
  
  writeRaster(fl_ext, file.path(FLOOD_DIR, sprintf("flood_ext_%s_01deg.tif", PERIOD)), overwrite = TRUE)
  writeRaster(fl_3,   file.path(FLOOD_DIR, sprintf("flood_cat3_%s_01deg.tif", PERIOD)), overwrite = TRUE)
}else{
  fl_ext <- rast(file.path(FLOOD_DIR, "flood_ext_100yr_01deg.tif"))
  fl_3   <- rast(file.path(FLOOD_DIR, "flood_cat3_100yr_01deg.tif"))
}

# v <- values(fl_ext); v <- v[v > 0]
# summary(v); quantile(v, c(.5, .75, .9, .99))
# v <- values(fl_3); v <- v[v > 0]
# summary(v); quantile(v, c(.5, .75, .9, .99))

# fl <- resample(fl, rain_template, method = "bilinear")


