# ============================================================================
# DL_ibtracs.R : download (or refresh) the IBTrACS CSV
# ----------------------------------------------------------------------------
# Reads   IBTRACS (config_data.R)
# Writes  data/raw/best_track/ibtracs/ibtracs.<subset>.list.<version>.csv
#         (= IBTRACS_CSV, read by run_wind.R and run_rain.R)
#         the replaced copy goes to .../ibtracs/archive/, dated
#
# Idempotent: downloads only when the file is missing or the NCEI copy is
# newer than yours. Run it again any time; set FORCE_IBTRACS <- TRUE to force.
# ============================================================================

if (!exists("ROOT")) source("config.R")
source(file.path(CODE_DIR, "00_data", "fn-&-data.R"))

FORCE_IBTRACS <- get0("FORCE_IBTRACS", ifnotfound = FALSE)

fname <- sprintf("ibtracs.%s.list.%s.csv", IBTRACS$subset, IBTRACS$version)
url   <- sprintf("%s/%s/access/csv/%s", IBTRACS$base_url, IBTRACS$version, fname)
dest  <- IBTRACS_CSV

# -- 1. is there a newer IBTrACS version than the one in config_data.R? ---------
idx <- tryCatch(http_get(paste0(IBTRACS$base_url, "/")), error = function(e) "")
vers <- sort(unique(regmatches(idx, gregexpr("v\\d{2}r\\d{2}", idx))[[1]]))
if (length(vers) && tail(vers, 1) > IBTRACS$version)
  warning(sprintf("IBTrACS %s is available (config uses %s): change IBTRACS$version in config_data.R",
                  tail(vers, 1), IBTRACS$version), call. = FALSE)

# -- 2. download if missing or stale --------------------------------------------
remote_time <- http_last_modified(url)
local_time  <- if (file.exists(dest)) file.mtime(dest) else as.POSIXct(NA)
need <- FORCE_IBTRACS || !file.exists(dest) ||
  (!is.na(remote_time) && remote_time > local_time)

if (!need) {
  msg("IBTrACS %s up to date (server copy %s)", IBTRACS$version, format(remote_time))
} else {
  if (file.exists(dest)) {
    arch <- file.path(dirname(dest), "archive",
                      sub("\\.csv$", sprintf("_%s.csv", format(local_time, "%Y%m%d")), fname))
    dir.create(dirname(arch), showWarnings = FALSE, recursive = TRUE)
    file.copy(dest, arch, overwrite = TRUE)
    msg("Previous copy archived: %s", arch)
  }
  msg("Downloading %s (~350 MB) ...", url)
  download_atomic(url, dest)
  if (!is.na(remote_time)) Sys.setFileTime(dest, remote_time)
  log_manifest("ibtracs", dest, url, note = paste("server time", format(remote_time)))
}

# -- 3. coverage report ---------------------------------------------------------
# Row 2 of the file holds units, so everything is read as text.
ib <- fread(dest, select = c("SID", "SEASON", "BASIN", "ISO_TIME", "TRACK_TYPE"),
            colClasses = "character", showProgress = FALSE)[-1]
ib <- ib[BASIN == "WP"]
ib[, t := as.POSIXct(ISO_TIME, tz = "UTC")]
last_t <- max(ib$t, na.rm = TRUE)
end_ym <- format(as.Date(sprintf("%d-%02d-01", SAMPLE$LY, SAMPLE$LP)), "%Y-%m")
prov <- ib[t >= as.POSIXct(sprintf("%d-01-01", SAMPLE$LY - 1), tz = "UTC") &
             grepl("PROVISIONAL", toupper(TRACK_TYPE)), uniqueN(SID)]

IBTRACS_STATUS <- data.table(
  source = "IBTrACS", version = IBTRACS$version,
  last_month = format(last_t, "%Y-%m"),
  note = sprintf("%d WP storms since %d still provisional (positions may be revised in later releases)",
                 prov, SAMPLE$LY - 1))
msg("IBTrACS WP: last position %s; sample ends %s", format(last_t), end_ym)
if (format(last_t, "%Y-%m") < end_ym)
  warning("IBTrACS does not reach the end of SAMPLE", call. = FALSE)
