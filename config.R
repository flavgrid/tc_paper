# ============================================================================
# config.R : paths shared by every script
# ----------------------------------------------------------------------------
# Open the project (tc_paper.Rproj) or setwd() to the repository root before
# running anything. To run from elsewhere, set the environment variable
# TC_PAPER_ROOT to the repository root.
# ============================================================================

ROOT <- normalizePath(Sys.getenv("TC_PAPER_ROOT", unset = getwd()), winslash = "/")
if (!file.exists(file.path(ROOT, "config.R")))
  stop("Run from the repository root (or set TC_PAPER_ROOT). Current: ", ROOT)
setwd(ROOT)

CODE_DIR  <- file.path(ROOT, "R")
EST_IN    <- file.path(ROOT, "est_inputs")      # estimation inputs (in git)
DIR_RAW   <- file.path(ROOT, "data/raw")        # raw data (not in git, see README)
DIR_GEN   <- file.path(ROOT, "data/generated")  # intermediate data (not in git)
OUT_EST   <- file.path(ROOT, "output/estimation")
OUT_PAPER <- file.path(ROOT, "output/paper")    # figures and tables used in the paper

for (d in c(OUT_EST, OUT_PAPER)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Data vintage (sample end, IBTrACS version, CPI geography, IMERG settings)
source(file.path(ROOT, "config_data.R"))

# Raw inputs whose names depend on the data vintage
IBTRACS_CSV    <- file.path(DIR_RAW, "best_track/ibtracs",
                            sprintf("ibtracs.%s.list.%s.csv", IBTRACS$subset, IBTRACS$version))
IMERG_DIR      <- file.path(DIR_RAW, "imerg_recip")          # IMERG_YYYYMMDD_HHMMSS.nc4
IMERG_MANIFEST <- file.path(DIR_RAW, "imerg_manifest.csv")   # run (final/late) of each file
