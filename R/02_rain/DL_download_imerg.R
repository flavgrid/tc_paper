rm(list=ls())
gc()
library(curl)
library(ncdf4)
library(terra)
library(data.table)

source("config.R")
# gpm_imerg.txt: list of OPeNDAP links exported from NASA GES DISC (GPM_3IMERGHH v07)
urls <- readLines(file.path(DIR_RAW, "gpm_imerg.txt"))
# Drop the two documentation links
urls <- urls[-(1:2)]
# Extract the datetime string (e.g., "20000101-S000000")
ncharfp <- nchar("https://gpm1.gesdisc.eosdis.nasa.gov/opendap/GPM_L3/GPM_3IMERGHH.07/2007/200/3B-HHR.MS.MRG.3IMERG.")
url_dt_str <- paste0(substr(urls, ncharfp+1, ncharfp+8), substr(urls, ncharfp+11, ncharfp+16))
url_times <- as.POSIXct(url_dt_str, format = "%Y%m%d%H%M%S", tz = "UTC")


# Output folder
out_dir <- file.path(DIR_RAW, "imerg_recip")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Build a filename from each URL's timestamp
url_dt_str <- sub(".*3IMERG\\.(\\d{8})-S(\\d{6})-E.*", "\\1_\\2", urls)
filenames <- paste0("IMERG_", url_dt_str, ".nc4")

# Check what's already downloaded
already <- list.files(out_dir, pattern = "\\.nc4$")
todo <- which(!filenames %in% already)

cat("Total:", length(filenames), "| Already done:", length(already), "| Remaining:", length(todo), "\n")

# Cookie jar to persist the URS auth handshake across all requests
cookie_file <- file.path(DIR_RAW, "urs_cookies.txt")

h <- new_handle()
handle_setopt(h,
              netrc = TRUE,
              netrc_file = file.path(Sys.getenv("USERPROFILE", path.expand("~")), "_netrc"),   # NASA Earthdata login
              cookiefile = "",   # read cookies from here
              cookiejar  = cookie_file,   # write/update cookies here
              followlocation = TRUE,
              connecttimeout = 60,
              timeout = 300
)

for (i in todo) {
  dest <- file.path(out_dir, filenames[i])
  
  success <- FALSE
  for (attempt in 1:3) {
    result <- try(curl_download(urls[i], destfile = dest, handle = h), silent = TRUE)
    if (!inherits(result, "try-error")) {
      success <- TRUE
      break
    }
    Sys.sleep(5 * attempt)  # wait longer each retry: 5s, 10s, 15s
  }
  
  if (!success) {
    cat("FAILED after 3 attempts:", filenames[i], "\n")
    if (file.exists(dest)) file.remove(dest)  # remove partial file
  }
  
  if (i %% 500 == 0) cat("Done:", i, "/", length(filenames), "\n")
  Sys.sleep(0.5)
}


