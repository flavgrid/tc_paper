# ============================================================================
# update_data.R : fetch the newest raw data, then say how far each source goes
# ----------------------------------------------------------------------------
# Run on your own machine, from the repository root (the downloads need the
# internet and, for IMERG, your Earthdata login). Every step is idempotent:
# run it as often as you like, it only fetches what changed or is missing.
#
#   1. IBTrACS   -> data/raw/best_track/ibtracs/   (R/00_data/DL_ibtracs.R)
#   2. PSA CPI   -> est_inputs/cpi_*.csv, weights_*.csv (R/00_data/DL_cpi_psa.R)
#   3. IMERG     -> data/raw/imerg_recip/          (R/00_data/DL_imerg.R, slow)
#
# Then rebuild the shocks and the results: in run_all.R set wind and rain to
# TRUE, and source("run_all.R"). Only storms / months whose inputs changed are
# recomputed in the rain build; the wind build reruns when the tracks change.
# ============================================================================

source("config.R")

STEPS <- c(ibtracs = TRUE,
           cpi     = TRUE,
           imerg   = TRUE)

status <- list()
run_step <- function(name, script, status_obj) {
  cat(sprintf("\n===== %s =====\n", script))
  env <- new.env()
  r <- tryCatch({ sys.source(file.path(CODE_DIR, "00_data", script), envir = env); TRUE },
                error = function(e) { message("FAILED: ", conditionMessage(e)); FALSE })
  if (r && exists(status_obj, envir = env)) get(status_obj, envir = env)
  else data.table::data.table(source = name, version = NA, last_month = NA, note = "step failed")
}
if (STEPS[["ibtracs"]]) status$ibtracs <- run_step("IBTrACS", "DL_ibtracs.R", "IBTRACS_STATUS")
if (STEPS[["cpi"]])     status$cpi     <- run_step("PSA CPI", "DL_cpi_psa.R", "CPI_STATUS")
if (STEPS[["imerg"]])   status$imerg   <- run_step("IMERG",   "DL_imerg.R",   "IMERG_STATUS")

# ----------------------------------------------------------------------------
# Status: can SAMPLE be estimated with what is on disk?
# ----------------------------------------------------------------------------
st <- data.table::rbindlist(status, fill = TRUE)
end_ym <- sprintf("%04d-%02d", SAMPLE$LY, SAMPLE$LP)
st[, covers_sample := !is.na(last_month) & last_month >= end_ym]
cat(sprintf("\n===== Data status (sample %d-%02d to %s) =====\n", SAMPLE$FY, SAMPLE$FP, end_ym))
print(st)
data.table::fwrite(cbind(checked_utc = format(Sys.time(), "%Y-%m-%d %H:%M", tz = "UTC"), st),
                   file.path(DIR_RAW, "_data_status.csv"))
if (!all(st$covers_sample))
  message("\nSome sources stop before ", end_ym, ". Either wait and rerun update_data.R, ",
          "or move SAMPLE$LY / SAMPLE$LP in config_data.R to the earliest last_month above.")
