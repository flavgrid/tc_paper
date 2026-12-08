# ============================================================================
# A_setup.R : builds output/estimation/list_df.RDS from est_inputs/
# ----------------------------------------------------------------------------
# The caller sets SELECT_DATA (1 headline + divisions, 2 food + subgroups),
# FY/FP/LY/LP (sample) and OUT_DIR, then sources this file in a new env.
# depvar     : log changes used by the fixest scripts (cat_1_1 dropped when
#              SELECT_DATA = 1, so that columns line up with effwgt)
# depvar_all : the same rows with every series kept (custom engine)
# ============================================================================

filep <- function(x){
  return(file.path("est_inputs", x))
}

# ============================================================================
# 0a. Load the two shocks panel and the CPI data
# ============================================================================
pnl_r_wind  <- read.csv(filep("panel_wind.csv"))
pnl_r_rain  <- read.csv(filep("panel_rain.csv"))

pnl_ctrl  <- readRDS(filep("panel_control.RDS"))
pnl_r_ctrl <- as.data.frame(Reduce(function(x, y) merge(x, y, by = c("region", "date"), all = TRUE),
                   pnl_ctrl))

wind_catalog <- read.csv(filep("wind_catalog.csv"), stringsAsFactors = FALSE)
rain_catalog <- read.csv(filep("rain_catalog.csv"), stringsAsFactors = FALSE)
ctrl_catalog <- read.csv(filep("catalog_control.csv"), stringsAsFactors = FALSE)

cpi_files <- c("cpi_main.csv", "cpi_food.csv", "cpi_other.csv", "cpi_food_sub.csv", "cpi_cat47.csv")
cpi_catalog <- read.csv(filep(paste0("catalog_", cpi_files[SELECT_DATA])), stringsAsFactors = FALSE)
pnl_r_cpis  <- read.csv(filep(cpi_files[SELECT_DATA]))

# cat_12 (insurance and financial services) is unavailable before ~2018 in the
# so we drop it (bc it contaminates the packr functions)
if (SELECT_DATA == 1) pnl_r_cpis$cat_12 <- NULL

if (SELECT_DATA == 2 && !"cat_food_0" %in% names(pnl_r_cpis)) {
  food <- read.csv(filep("cpi_main.csv"))[, c("region", "date", "cat_1_1")]
  names(food)[3] <- "cat_food_0"
  pnl_r_cpis <- merge(food, pnl_r_cpis, by = c("region", "date"))
}

# ============================================================================
# 0b. Create a date column
# ============================================================================
pnl_r_rain$date <- as.Date(paste0(pnl_r_rain$year, "-",
                                  pnl_r_rain$month, "-01"))
pnl_r_wind$date <- as.Date(paste0(pnl_r_wind$year, "-",
                                  pnl_r_wind$month, "-01"))
pnl_r_ctrl$date <- as.Date(paste0(pnl_r_ctrl$year, "-",
                                  pnl_r_ctrl$month, "-01"))
# ============================================================================
# 0c. Cut the sample to match the date
# ============================================================================
pnl_r_cpis <- pnl_r_cpis[pnl_r_cpis$date >= as.Date(paste0(FY, "-", FP, "-01")) 
                         & pnl_r_cpis$date <= as.Date(paste0(LY, "-", LP, "-01")),]
pnl_r_rain <- pnl_r_rain[pnl_r_rain$date >= as.Date(paste0(FY, "-", FP, "-01")) 
                         & pnl_r_rain$date <= as.Date(paste0(LY, "-", LP, "-01")),]
pnl_r_wind <- pnl_r_wind[pnl_r_wind$date >= as.Date(paste0(FY, "-", FP, "-01")) 
                         & pnl_r_wind$date <= as.Date(paste0(LY, "-", LP, "-01")),]
pnl_r_ctrl <- pnl_r_ctrl[pnl_r_ctrl$date >= as.Date(paste0(FY, "-", FP, "-01")) 
                         & pnl_r_ctrl$date <= as.Date(paste0(LY, "-", LP, "-01")),]

# ============================================================================
# 0d. Arrange all panels by (region) then (date)
# ============================================================================
pnl_r_cpis <- pnl_r_cpis %>% arrange(region, date)
pnl_r_wind <- pnl_r_wind %>% arrange(region, date)
pnl_r_rain <- pnl_r_rain %>% arrange(region, date)
pnl_r_ctrl <- pnl_r_ctrl %>% arrange(region, date)


stopifnot(nrow(pnl_r_wind) == nrow(pnl_r_cpis),
          nrow(pnl_r_rain) == nrow(pnl_r_cpis),
          identical(pnl_r_wind$region, pnl_r_cpis$region),
          identical(as.character(pnl_r_wind$date), as.character(pnl_r_cpis$date)),
          identical(pnl_r_rain$region, pnl_r_cpis$region),
          identical(as.character(pnl_r_rain$date), as.character(pnl_r_cpis$date)),
          identical(pnl_r_ctrl$region, pnl_r_cpis$region),
          identical(as.character(pnl_r_ctrl$date), as.character(pnl_r_cpis$date)))

# ============================================================================
# 1. Compute the log differences of CPI to get inflation rates
# ============================================================================

# -- Separate numeric and ID columns -----------------------------------------
num_col <- which(sapply(pnl_r_cpis, is.numeric)) 
base_col <- setdiff(1:ncol(pnl_r_cpis), num_col)
ids <- pnl_r_cpis[,base_col]

# -- Construct numerical date and ID date vectors ----------------------------
date_vec <- unique(ids$date)
period_bin <- 1
cal_obj <- cal_make(FY, LY, FP, LP, period_bin)
date_num <- setNames(cal_obj$calvec_m, date_vec)
ids$date_num <- date_num[ids$date] # for plots

# -- Extract region and create an numerical region ID vector -----------------
region_vec <- unique(ids$region)
region_id <- setNames(seq_along(region_vec), region_vec)
ids$region_id <- region_id[ids$region]

# -- Transform all CPI in log-difference -------------------------------------
transf_col <- fct_panel_trs(x = pnl_r_cpis[, num_col], 
                            y = ids$region_id, fct = ld_transfo)

# -- Clean the introduced NA rows in our matrices ---------------------------- 
packr_otp <- packr(as.matrix(transf_col))
df <- packr_otp$mat
ids <- ids[-packr_otp$na_rows,]

date_vec <- unique(ids$date)
date_id <- setNames(seq_along(date_vec), date_vec)
ids$date_id <- date_id[ids$date]

# ============================================================================
# 2. Construct the shock matrices
# ============================================================================

# -- Exclude the same rows excluded after the LD transform -------------------
pnl_r_wind <- pnl_r_wind[-(packr_otp$na_rows),]
pnl_r_rain <- pnl_r_rain[-(packr_otp$na_rows),]
pnl_r_ctrl <- pnl_r_ctrl[-(packr_otp$na_rows),]


# ============================================================================
# 0f. catalogs -
# ============================================================================

wind_sub <- select_measures(pnl_r_wind, wind_catalog, "wind")
rain_sub <- select_measures(pnl_r_rain, rain_catalog, "rain")
ctrl_sub <- select_measures(pnl_r_ctrl, ctrl_catalog, "ctrl")

rownames(df) = NULL
rownames(ids) = NULL
rownames(wind_sub) = NULL 
rownames(rain_sub) = NULL
rownames(ctrl_sub) = NULL

dates_vec <- unique(ids$date)

# Invariant weights
depvar_all <- as.data.frame(df)   # all series, cat_1_1 included (custom engine)

if (SELECT_DATA == 1) {  
  wmat   <- read.csv(filep("weights_hdl.csv"))
  df <- as.data.frame(df[, !(colnames(df)%in%"cat_1_1")])
  pool_cat <- colnames(df)[!(colnames(df) %in% "cat_0")]
  P0 <- pnl_r_cpis$cat_0
}

if(SELECT_DATA == 2){
  wmat  <- read.csv(filep("weights_food.csv"))
  df <- as.data.frame(df)
  pool_cat <- colnames(df)[!(colnames(df) %in% "cat_food_0")]
  P0 <- pnl_r_cpis$cat_food_0
}

if (SELECT_DATA == 5) {                                   
  wmat <- read.csv(filep(paste0("weights_", DIV, ".csv")))
  pool_cat <- grep(paste0("^", DIV, "_"), colnames(df), value = TRUE)
  df   <- as.data.frame(df[, c(DIV, pool_cat)])        # parent first, then its sub-indices
  P0   <- pnl_r_cpis[[DIV]]
}

wmatp       <- wmat[-1, -(2)]
wmatp[,-1]       <- wmatp[, -1]/wmat[-1,2]
wmatp <- as.data.frame(wmatp)

wmatp[, pool_cat] <- wmatp[, pool_cat] / rowSums(wmatp[, pool_cat])

# effective log weights (see the paper's appendix)
lag1 <- function(x) ave(x, pnl_r_cpis$region, FUN = function(v) c(NA, head(v, -1)))
A    <- function(x) { x1 <- lag1(x); g <- x / x1 - 1; d <- log(x) - log(x1)
ifelse(abs(x - x1) < 1e-8, 1, g / d) }

W  <- as.matrix(wmatp[match(pnl_r_cpis$region, wmatp$region), pool_cat])  # w_k by row
EW <- sapply(pool_cat, function(k) {
  x <- pnl_r_cpis[[k]]
  W[, k] * lag1(x) / lag1(P0) * A(x) / A(P0)
})
EW <- EW[-packr_otp$na_rows, ]        # align with df and ids
colnames(EW) <- paste0("effw_", pool_cat)

EW <- as.data.frame(EW)

#-- Combine everything in a list and save ------------------------------------
list_df <- list("depvar" = df,
                "depvar_all" = depvar_all,
                "effwgt" = EW,
                "wshock" = wind_sub,
                "rshock" = rain_sub,
                "cshock"   = ctrl_sub,
                "ids_df" = ids)

catalog <- list("wind_catalog" = wind_catalog,
                "rain_catalog" = rain_catalog,
                "ctrl_catalog" = ctrl_catalog,
                "cpi_catalog"  = cpi_catalog)

saveRDS(list_df, file.path(OUT_DIR, "list_df.RDS"))
saveRDS(catalog, file.path(OUT_DIR, "catalog.RDS"))

cat("Lists created without errors!\n")

rm(list=ls())