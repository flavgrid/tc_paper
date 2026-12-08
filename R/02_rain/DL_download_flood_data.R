library(jsonlite)

# =============================================================================
# 000_download_flood_data.R
# -----------------------------------------------------------------------------
# Downloads every province's flood-extent zip from the Project NOAH dataset
# on Hugging Face, for all three return periods. 
# =============================================================================

REPO   <- "bettergovph/project-noah-hazard-maps"
BRANCH <- "main"
source("config.R")
DEST   <- file.path(DIR_RAW, "flood")
PERIODS <- c("5yr", "25yr", "100yr")
MIN_BYTES <- 200   # below this, treat as an empty/no-data archive and skip

for (d in file.path(DEST, PERIODS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

list_files <- function(path) {
  url <- sprintf("https://huggingface.co/api/datasets/%s/tree/%s/%s",
                 REPO, BRANCH, utils::URLencode(path))
  fromJSON(url)
}

for (period in PERIODS) {
  cat(sprintf("\n=== %s ===\n", period))
  listing <- list_files(sprintf("Flood/%s", period))
  zips <- listing[listing$type == "file" & grepl("\\.zip$", listing$path), ]
  cat(sprintf("  %d province files listed\n", nrow(zips)))
  
  for (i in seq_len(nrow(zips))) {
    rel  <- zips$path[i]
    size <- zips$size[i]
    dest <- file.path(DEST, period, basename(rel))
    
    if (size < MIN_BYTES) {
      cat(sprintf("  SKIP (empty, %d bytes): %s\n", size, basename(rel)))
      next
    }
    if (file.exists(dest) && file.size(dest) == size) next   # already downloaded, verified
    
    url <- sprintf("https://huggingface.co/datasets/%s/resolve/%s/%s",
                   REPO, BRANCH, utils::URLencode(rel))
    
    ok <- FALSE
    for (attempt in 1:2) {
      tryCatch({
        suppressWarnings(download.file(url, dest, mode = "wb", quiet = TRUE))
        if (file.exists(dest) && file.size(dest) == size) { ok <- TRUE; break }
      }, error = function(e) NULL)
    }
    if (!ok) cat(sprintf("  FAILED (size mismatch after retry): %s\n", basename(rel)))
  }
  cat(sprintf("  done: %d files in %s\n",
              length(list.files(file.path(DEST, period), pattern = "\\.zip$")),
              file.path(DEST, period)))
}