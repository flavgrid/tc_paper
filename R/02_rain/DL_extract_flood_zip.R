source("config.R")
FLOOD_DIR <- file.path(DIR_RAW, "flood")

for (period in c("5yr", "25yr", "100yr")) {
  zips <- list.files(file.path(FLOOD_DIR, period), pattern = "\\.zip$", full.names = TRUE)
  out_dir <- file.path(FLOOD_DIR, paste0(period, "_unzipped"))
  dir.create(out_dir, showWarnings = FALSE)
  
  cat(sprintf("%s: extracting %d files...\n", period, length(zips)))
  for (z in zips) {
    dest <- file.path(out_dir, tools::file_path_sans_ext(basename(z)))
    if (dir.exists(dest) && length(list.files(dest, pattern = "\\.shp$", recursive = TRUE))) next  # already done
    dir.create(dest, showWarnings = FALSE)
    tryCatch(unzip(z, exdir = dest),
             error = function(e) cat(sprintf("  FAILED: %s\n", basename(z))))
  }
  cat(sprintf("  done: %d folders in %s\n", length(list.dirs(out_dir, recursive = FALSE)), out_dir))
}