# ============================================================================
# DL_imerg.R : IMERG half-hourly files for the sample months
# ----------------------------------------------------------------------------
# Replaces R/02_rain/DL_download_imerg.R: no URL list to export by hand from
# GES DISC any more. Granule names come from NASA's CMR catalogue (public),
# the data from GES DISC OPeNDAP, cut to the Philippine box (IMERG$subset).
#
# Reads   SAMPLE, IMERG (config_data.R); an Earthdata login in IMERG$netrc
#         (Windows: %USERPROFILE%/_netrc, one line:
#          machine urs.earthdata.nasa.gov login <user> password <password>)
#         and "NASA GESDISC DATA ARCHIVE" approved in your Earthdata profile.
# Writes  data/raw/imerg_recip/IMERG_YYYYMMDD_HHMMSS.nc4  (same names as before)
#         data/raw/imerg_manifest.csv   run (final / late) of each new file
#         data/raw/imerg_coverage.csv   per month: final, late, missing
#
# Idempotent and resumable: only months with missing files, or with Late-run
# files that now have a Final version, are looked up and downloaded. Files are
# written as .part and renamed when complete. Files already on disk without a
# manifest entry (the 2000-2024 download) count as Final.
# ============================================================================

if (!exists("ROOT")) source("config.R")
source(file.path(CODE_DIR, "00_data", "fn-&-data.R"))
suppressPackageStartupMessages(library(ncdf4))

dir.create(IMERG_DIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(IMERG$netrc))
  stop("No Earthdata credentials at ", IMERG$netrc, " (see the header of this script).")

months <- ym_seq(SAMPLE$FY, SAMPLE$FP, SAMPLE$LY, SAMPLE$LP)
month_slots <- function(m) {                      # the half-hour stamps of a month
  t0 <- as.POSIXct(paste0(m, "-01"), tz = "UTC")
  seq(t0, seq(t0, by = "1 month", length.out = 2)[2] - 1800, by = "30 min")
}
n_exp <- setNames(vapply(months, function(m) length(month_slots(m)), 1L), months)

# expected grid size, from the subset string (lon[a:b], lat[a:b])
idx_len <- function(v) { r <- as.integer(strsplit(sub(sprintf(".*\\b%s\\[(\\d+:\\d+)\\].*", v), "\\1", IMERG$subset), ":")[[1]]); r[2] - r[1] + 1L }
N_LON <- idx_len("lon"); N_LAT <- idx_len("lat")

# ----------------------------------------------------------------------------
# What is on disk
# ----------------------------------------------------------------------------
read_manifest <- function() {
  if (file.exists(IMERG_MANIFEST)) fread(IMERG_MANIFEST, colClasses = "character")
  else data.table(file = character(), run = character(), granule = character(),
                  downloaded_utc = character(), bytes = character())
}
local_state <- function() {
  f <- list.files(IMERG_DIR, pattern = "^IMERG_\\d{8}_\\d{6}\\.nc4$")
  man <- read_manifest()
  man <- man[, .SD[.N], by = file]                      # last entry per file wins
  d <- data.table(file = f, ym = paste0(substr(f, 7, 10), "-", substr(f, 11, 12)))
  d[man, run := i.run, on = "file"]
  d[is.na(run), run := "final"]                         # legacy download = Final
  d
}

# ----------------------------------------------------------------------------
# CMR: granule names of one collection over one month
# ----------------------------------------------------------------------------
cmr_month <- function(short_name, ym) {
  t0 <- as.POSIXct(paste0(ym, "-01"), tz = "UTC")
  t1 <- seq(t0, by = "1 month", length.out = 2)[2] - 1
  url <- sprintf("%s?short_name=%s&version=%s&temporal=%s,%s&page_size=2000&sort_key=start_date",
                 IMERG$cmr, short_name, IMERG$version,
                 format(t0, "%Y-%m-%dT%H:%M:%SZ"), format(t1, "%Y-%m-%dT%H:%M:%SZ"))
  e <- fromJSON(http_get(url))$feed$entry
  if (is.null(e) || !length(e))
    return(data.table(granule = character(), t = as.POSIXct(character()), file = character(), url = character()))
  d <- data.table(granule = e$producer_granule_id,
                  t = as.POSIXct(e$time_start, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC"))
  d[, file := sprintf("IMERG_%s.nc4", format(t, "%Y%m%d_%H%M%S"))]
  d[, url := sprintf("%s/%s.%s/%s/%s/%s.nc4?%s", IMERG$opendap, short_name, IMERG$version,
                     format(t, "%Y"), format(t, "%j"), granule, IMERG$subset)]
  unique(d, by = "file")
}

# ----------------------------------------------------------------------------
# Download a batch (parallel when curl >= 5 provides multi_download)
# ----------------------------------------------------------------------------
auth_opts <- list(netrc = TRUE, netrc_file = IMERG$netrc, followlocation = TRUE,
                  cookiefile = "", connecttimeout = 60, timeout = 300)

check_nc <- function(path) {
  ok <- tryCatch({
    nc <- nc_open(path); on.exit(nc_close(nc))
    "precipitation" %in% names(nc$var) && nc$dim$lat$len == N_LAT && nc$dim$lon$len == N_LON
  }, error = function(e) FALSE)
  isTRUE(ok)
}

download_batch <- function(todo, run) {
  if (!nrow(todo)) return(invisible(0L))
  dest <- file.path(IMERG_DIR, todo$file); part <- paste0(dest, ".part")
  if (exists("multi_download", asNamespace("curl"))) {
    res <- do.call(curl::multi_download,
                   c(list(urls = todo$url, destfiles = part, progress = FALSE), auth_opts))
    ok <- !is.na(res$success) & res$success & res$status_code == 200
    if (any(res$status_code %in% c(401, 403)))
      stop("Earthdata refused the login (HTTP 401/403): check ", IMERG$netrc,
           " and that GES DISC is authorised in your Earthdata profile.")
  } else {
    h <- do.call(new_handle, auth_opts)
    ok <- vapply(seq_len(nrow(todo)), function(i) {
      for (k in 1:3) {
        r <- tryCatch(curl_download(todo$url[i], part[i], handle = h, quiet = TRUE), error = function(e) NULL)
        if (!is.null(r)) return(TRUE)
        Sys.sleep(5 * k)
      }
      FALSE
    }, TRUE)
  }
  ok <- ok & file.exists(part) & file.size(part) > 1000
  # open one file per batch (or all, if check_existing) to catch a wrong subset
  chk <- if (IMERG$check_existing) which(ok) else head(which(ok), 1)
  for (i in chk) if (!check_nc(part[i])) {
    ok[i] <- FALSE
    if (i == chk[1]) stop("Downloaded file is not the expected IMERG subset: ", todo$url[i])
  }
  for (i in which(ok)) { if (file.exists(dest[i])) unlink(dest[i]); file.rename(part[i], dest[i]) }
  unlink(part[file.exists(part)])
  if (any(ok))
    fwrite(data.table(file = todo$file[ok], run = run, granule = todo$granule[ok],
                      downloaded_utc = format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                      bytes = file.size(dest[ok])),
           IMERG_MANIFEST, append = file.exists(IMERG_MANIFEST))
  if (any(!ok)) msg("  %d downloads failed (will be retried on the next run)", sum(!ok))
  invisible(sum(ok))
}

# ----------------------------------------------------------------------------
# Main loop: one month at a time
# ----------------------------------------------------------------------------
st <- local_state()
cnt <- st[, .(n = .N, n_late = sum(run == "late")), by = ym]
todo_months <- months[!months %in% cnt[n >= n_exp[ym] & n_late == 0, ym]]
msg("IMERG: %d sample months, %d complete in Final, %d to look up",
    length(months), length(months) - length(todo_months), length(todo_months))

for (m in todo_months) {
  have <- st[st$ym == m]
  fin  <- cmr_month(IMERG$final, m)
  # Final files we do not have yet, including those we hold as Late
  n_fin  <- download_batch(fin[!file %in% have[run == "final", file]], "final")
  n_late <- 0L
  if (IMERG$late_fill) {
    slots <- sprintf("IMERG_%s.nc4", format(month_slots(m), "%Y%m%d_%H%M%S"))
    gap   <- setdiff(slots, c(fin$file, have$file))
    if (length(gap)) n_late <- download_batch(cmr_month(IMERG$late, m)[file %in% gap], "late")
  }
  msg("%s: Final on CMR %4d | downloaded Final %4d, Late %4d", m, nrow(fin), n_fin, n_late)
}

# ----------------------------------------------------------------------------
# Coverage
# ----------------------------------------------------------------------------
st  <- local_state()
cov <- data.table(ym = months, expected = n_exp[months])
cov <- merge(cov, st[, .(final = sum(run == "final"), late = sum(run == "late")), by = ym],
             by = "ym", all.x = TRUE)
cov[is.na(final), final := 0L][is.na(late), late := 0L][, missing := expected - final - late]
fwrite(cov, file.path(DIR_RAW, "imerg_coverage.csv"))

last_full <- function(ok) { r <- rle(ok); if (!r$values[1]) NA_character_ else cov$ym[r$lengths[1]] }
IMERG_STATUS <- data.table(
  source = "IMERG", version = IMERG$version,
  last_month = last_full(cov$missing == 0),
  note = sprintf("Final complete to %s; %d months use Late-run files; %d files missing",
                 last_full(cov$late == 0 & cov$missing == 0), sum(cov$late > 0), sum(cov$missing)))
print(cov[late > 0 | missing > 0])
