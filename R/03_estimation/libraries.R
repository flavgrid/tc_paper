# ============================================================================
# libraries.R : packages for the estimation and descriptive scripts
# ============================================================================
pkgs <- c("data.table", "ggplot2", "patchwork", "dplyr", "lubridate",
          "fixest", "ggrepel", "readxl")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
invisible(lapply(pkgs, library, character.only = TRUE))
