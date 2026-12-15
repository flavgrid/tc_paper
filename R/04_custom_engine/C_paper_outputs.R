# ============================================================================
# C_paper_outputs.R : figures and tables for the paper
# ----------------------------------------------------------------------------
# Run baseline_runs.R first (baseline results for all CPI categories).
# Section 3 estimates the fixed-effects variants it needs for its table.
# ============================================================================

source("config.R")
R_DIR    <- file.path(CODE_DIR, "04_custom_engine")
OUT_DIR  <- OUT_EST
PAPER    <- OUT_PAPER

source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/fn-&-setup.R"))
source(file.path(R_DIR, "fn-&-build_estim_data.R"))
source(file.path(R_DIR, "fn-&-build_design.R"))
source(file.path(R_DIR, "fn-&-run_spec.R"))
source(file.path(R_DIR, "fn-&-paper_outputs.R"))

N_LAGS <- 12
tag_of <- function(dv, prefix = "baseline") paste0(prefix, "_", dv, "_", N_LAGS, "_seas")

FOOD     <- tag_of("cat_1_1")   # Food (01.1); use "cat_1" for food + non-alc. bev.
HEADLINE <- tag_of("cat_0")

# ============================================================================
# 1. FIGURES
# ============================================================================

# -- Figure 1 (main text): food vs headline, cumulative, 4 severe shocks ------
f1 <- plot_paper_irf(c(Food = FOOD, Headline = HEADLINE), type = "cl")
save_paper_fig(f1, file.path(PAPER, "fig_irf_food_headline.pdf"), width = 6.3, height = 4.6)

# -- Figure 2 (main text): which CPI categories move? ---------------------
# Cumulative effect at a PRE-CHOSEN horizon (decide it once, e.g. 3 or 6).
COICOP_SHORT <- c(
  cat_0 = "Headline", cat_1 = "Food & non-alc. beverages", cat_2 = "Alcohol & tobacco",
  cat_3 = "Clothing & footwear", cat_4 = "Housing & utilities", cat_5 = "Furnishings",
  cat_6 = "Health", cat_7 = "Transport", cat_8 = "Information & comm.",
  cat_9 = "Recreation & culture", cat_10 = "Education", cat_11 = "Restaurants & accom.",
  cat_13 = "Personal care & misc.")
cat_tags <- setNames(vapply(names(COICOP_SHORT), tag_of, ""), COICOP_SHORT)

f2 <- plot_category_effects(cat_tags, blocks = c("w_cat_STY", "r_cat_torrential"),
                            h = 3, highlight = c("Headline", "Food & non-alc. beverages"),
                            xlab= "")
save_paper_fig(f2, file.path(PAPER, "fig_categories_h3.pdf"), width = 6.3, height = 3.6)

f2 <- plot_category_effects(cat_tags, blocks = c("w_cat_TY", "r_cat_intense"),
                            h = 3, highlight = c("Headline", "Food & non-alc. beverages"))
save_paper_fig(f2, file.path(PAPER, "fig_categories_h3_cat3.pdf"), width = 6.3, height = 3.6)

# -- Appendix: all 8 shocks for food, cumulative and pointwise -------------
fa <- plot_paper_irf(c(Food = FOOD), blocks = names(SHOCK_LABELS), ncol = 4, type = "cl")
save_paper_fig(fa, file.path(PAPER, "fig_app_food_all_cl.pdf"), width = 10, height = 5)
fb <- plot_paper_irf(c(Food = FOOD), blocks = names(SHOCK_LABELS), ncol = 4, type = "pw")
save_paper_fig(fb, file.path(PAPER, "fig_app_food_all_pw.pdf"), width = 7.5, height = 4.2)

# ============================================================================
# 2. TABLE: distributed-lag coefficients, food and headline side by side
# ============================================================================
latex_irf_table(
  c(Food = FOOD, Headline = HEADLINE),
  type     = "pw", horizons = 0:6, cum_rows = c(6, 12), layout = "side",
  caption  = "Effect of tropical cyclone shocks on food and headline inflation",
  label    = "tab:dl_food_headline",
  notes    = paste0("Regressions include lags 0--", N_LAGS, " of all wind (TS, STS, TY, STY) and ",
                    "rainfall (moderate, heavy, intense, torrential) categories, lags of non-TC ",
                    "rainfall, and region, time and region$\\times$calendar-month fixed effects. ",
                    "Only lags 0--6 of the most severe categories are reported. ",
                    "TY: typhoon; STY: super typhoon."),
  file     = file.path(PAPER, "tab_dl_food_headline.tex"))

# ============================================================================
# 3. TABLE: fixed-effects robustness (food), cumulative effects
# ----------------------------------------------------------------------------
# NOTE: region FE are nested in region x month FE. "No region FE" with
# region x month FE switched on gives the SAME estimates as the baseline,
# so it is not a separate column. Nested ladder instead:
#   (1) Region   (2) Region + Time   (3) Region x Month   (4) Region x Month + Time = baseline
# ============================================================================
SELECT_DATA <- 1; FP <- SAMPLE$FP; FY <- SAMPLE$FY; LP <- SAMPLE$LP; LY <- SAMPLE$LY   # config_data.R
source(file.path(CODE_DIR, "03_estimation/A_setup.R"), local = new.env())  # list_df.RDS for headline data
catalog   <- readRDS(file.path(OUT_DIR, "catalog.RDS"))
prep_data <- readRDS(file.path(OUT_DIR, "list_df.RDS"))
prep_data$depvar <- prep_data$depvar_all          # keep cat_1_1 as a dependent variable
WIND <- resolve_measure("cat", catalog$wind_catalog)
RAIN <- resolve_measure("cat", catalog$rain_catalog)

FE_SPECS <- list(                     # time_fe, region_fe, region_month
  fe_r   = c(FALSE, TRUE, FALSE),
  fe_rt  = c(TRUE,  TRUE, FALSE),
  fe_rm  = c(FALSE, TRUE, TRUE)
)
for (dv in c("cat_1_1", "cat_0")) {
  for (nm in names(FE_SPECS)) {
    s  <- FE_SPECS[[nm]]
    ed <- build_estim_data(prep_data, pl = N_LAGS, dep_v = dv, windm = WIND, rainm = RAIN,
                           ctrlm = "accum_ntc_AREA", lag_ctrl = c(accum_ntc_AREA = TRUE),
                           ctrl_catalog = catalog$ctrl_catalog, time_fe = s[1])
    dz <- build_design(ed, time_fe = s[1], region_fe = s[2], substr_fe = "time",
                       region_month = s[3])
    run_spec(dz, SAVE_DIR = OUT_DIR, label = paste0(nm, "_", dv, "_", N_LAGS),
             select_SEs = "dk", overwrite = FALSE)   # skips if already there
  }
}
fe_tag <- function(nm, dv) paste0(nm, "_", dv, "_", N_LAGS, if (FE_SPECS[[nm]][3]) "_seas" else "")

ck <- "\\checkmark"
latex_irf_table(
  c("(1)" = fe_tag("fe_r", "cat_1_1"), "(2)" = fe_tag("fe_rt", "cat_1_1"),
    "(3)" = fe_tag("fe_rm", "cat_1_1"), "(4)" = FOOD),
  type = "cl", horizons = c(1, 3, 6, 12), layout = "long",
  add_rows = list("Region FE"                  = c(ck, ck, ck, ck),
                  "Time FE"                    = c("", ck, "", ck),
                  "Region $\\times$ month FE"  = c("", "", ck, ck)),
  stats   = c("n", "r2"),
  caption = "Food prices: robustness to fixed effects",
  label   = "tab:fe_food",
  notes   = "Column (4) is the baseline. $h$ is months after the shock.",
  file    = file.path(PAPER, "tab_fe_food.tex"))

# ============================================================================
# 4. TABLE: cumulative effects on food prices
# ============================================================================
latex_irf_table(
  c(Food = FOOD),
  type     = "cl",
  horizons = c(0:6, 9, 12),
  layout   = "side",
  stats    = c("n", "r2"),
  caption  = "Cumulative effect of tropical cyclone shocks on food prices",
  label    = "tab:cl_food",
  notes    = paste0("Each entry is the cumulative sum of the distributed-lag coefficients ",
                    "from lag 0 to lag $h$, i.e. the effect on the food price level $h$ months ",
                    "after the shock. Standard errors use the full covariance of the lag ",
                    "coefficients. Regressions include lags 0--", N_LAGS, " of all wind (TS, STS, ",
                    "TY, STY) and rainfall (moderate, heavy, intense, torrential) categories, lags ",
                    "of non-TC rainfall, and region, time and region$\\times$calendar-month fixed ",
                    "effects. TY: typhoon; STY: super typhoon."),
  file     = file.path(PAPER, "tab_cl_food.tex"))

