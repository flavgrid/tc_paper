# ============================================================================
# fn-&-data.R : helpers shared by the download scripts in R/00_data/
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(curl)
  library(jsonlite)
})

MANIFEST_CSV <- file.path(DIR_RAW, "_manifest.csv")   # one row per download

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# -- logging -------------------------------------------------------------------
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")),
                         sprintf(...), "\n", sep = "")

#' Append one line to data/raw/_manifest.csv (what was downloaded, when, from where).
log_manifest <- function(dataset, file, source, note = "") {
  row <- data.table(dataset = dataset, file = file, source = source,
                    downloaded_utc = format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                    bytes = if (file.exists(file)) file.size(file) else NA_real_,
                    md5 = if (file.exists(file)) unname(tools::md5sum(file)) else NA_character_,
                    note = note)
  fwrite(row, MANIFEST_CSV, append = file.exists(MANIFEST_CSV))
}

# -- HTTP ------------------------------------------------------------------------
#' GET a URL into memory, with retries. Returns the body as text.
http_get <- function(url, tries = 4, wait = 5, handle = new_handle()) {
  for (k in seq_len(tries)) {
    r <- tryCatch(curl_fetch_memory(url, handle = handle), error = function(e) e)
    if (!inherits(r, "error") && r$status_code == 200) return(rawToChar(r$content))
    why <- if (inherits(r, "error")) conditionMessage(r) else paste("HTTP", r$status_code)
    if (k == tries) stop("GET failed (", why, "): ", url)
    Sys.sleep(wait * k)
  }
}

#' POST a JSON body, with retries (PXWeb rate limits answer 429/503).
http_post_json <- function(url, body, tries = 5, wait = 10) {
  txt <- as.character(toJSON(body, auto_unbox = TRUE))
  for (k in seq_len(tries)) {
    h <- new_handle()
    handle_setopt(h, copypostfields = txt)
    handle_setheaders(h, "Content-Type" = "application/json")
    r <- tryCatch(curl_fetch_memory(url, handle = h), error = function(e) e)
    if (!inherits(r, "error") && r$status_code == 200)
      return(rawToChar(r$content))
    why <- if (inherits(r, "error")) conditionMessage(r) else paste("HTTP", r$status_code)
    if (k == tries) stop("POST failed (", why, "): ", url)
    Sys.sleep(wait * k)
  }
}

#' Last-Modified header of a URL (POSIXct, UTC), NA if absent.
http_last_modified <- function(url) {
  h <- new_handle(nobody = TRUE)
  r <- curl_fetch_memory(url, handle = h)
  if (r$status_code != 200) stop("HEAD failed (HTTP ", r$status_code, "): ", url)
  hd <- parse_headers_list(r$headers)
  lm <- hd[["last-modified"]]
  if (is.null(lm)) return(as.POSIXct(NA))
  as.POSIXct(strptime(lm, "%a, %d %b %Y %H:%M:%S", tz = "UTC"))
}

#' Download to `dest` through a temporary file, so an interrupted download
#' never leaves a truncated file under the final name.
download_atomic <- function(url, dest, handle = new_handle()) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".part")
  on.exit(if (file.exists(tmp)) unlink(tmp))
  curl_download(url, tmp, handle = handle, quiet = TRUE)
  if (file.exists(dest)) unlink(dest)
  if (!file.rename(tmp, dest)) stop("Could not move ", tmp, " to ", dest)
  invisible(dest)
}

# -- small date helpers ------------------------------------------------------------
ym_seq <- function(fy, fp, ly, lp) {
  d <- seq(as.Date(sprintf("%d-%02d-01", fy, fp)), as.Date(sprintf("%d-%02d-01", ly, lp)), by = "month")
  format(d, "%Y-%m")
}
ym_label <- function(y, m) sprintf("%04d-%02d", as.integer(y), as.integer(m))
