# Tropical cyclones, heavy rainfall and regional CPI in the Philippines

Code for the paper. 17 regions, monthly, 2000–2024. Distributed-lag panel with 12
lags of wind categories (TS, STS, TY, STY) and TC-rain categories (moderate,
heavy, intense, torrential), lags of non-TC rainfall, region + time +
region × calendar-month fixed effects, Driscoll–Kraay standard errors.

## Quick start

1. Open `tc_paper.Rproj` in RStudio (or `setwd()` to this folder).
2. `source("run_all.R")`. By default it runs stages 3–4 from `est_inputs/`,
   which is in the repository.
3. Figures and tables used in the paper land in `output/paper/`.

Every script starts with `source("config.R")`, which sets all paths from the
repository root. Set the environment variable `TC_PAPER_ROOT` to run from
elsewhere.

## Pipeline

| Stage | Script(s) | Reads | Writes |
| --- | --- | --- | --- |
| 1. Wind shocks | `R/01_wind/run_wind.R` (stages A, B, C + `fn-&-*.R`) | IBTrACS, Xu et al. tracks, shapefiles, GHS-POP | `est_inputs/panel_wind.csv`, `wind_catalog.csv` |
| 2. Rain shocks + non-TC rain control | `R/02_rain/run_rain.R` (stages A–D + `fn-&-rain.R`) | IBTrACS, IMERG half-hourly, flood maps, shapefiles, GHS-POP | `est_inputs/panel_rain.csv`, `rain_catalog.csv`, `panel_control.RDS`, `catalog_control.csv` |
| 3. fixest engine | `R/03_estimation/hdl_est.R`, `fd_est.R`, `event_checks.R` | `est_inputs/` | `output/paper/irf_rustic.pdf`, `IC_ov.pdf`, `figest_contrib.pdf`, `figest_contribf2.pdf`, `contrib_ev.pdf`, …; `output/estimation/` |
| 3b. Sensitivity battery | `R/03_estimation/sens_battery.R` (+ `fn-&-sensitivity.R`) | `est_inputs/` | `output/estimation/sensitivity/` (leads, SEs, storm day, FE, sums, weighted measures, multiple testing) |
| 4. Custom engine | `R/04_custom_engine/baseline_runs.R`, then `C_paper_outputs.R` | `est_inputs/` | `output/paper/tab_cl_food.tex`, `tab_fe_food.tex`, `fig_categories_h3.pdf`, `fig_app_food_all_cl.pdf`, … |
| 5. Descriptives | `R/05_descriptives/run_descriptives.R` | raw data + outputs of stages 1–2 | `output/descriptives/` |

`R/03_estimation/A_setup.R` turns `est_inputs/` into `output/estimation/list_df.RDS`
(log changes, shocks, controls, effective weights). Every estimation script
re-runs it with its own `SELECT_DATA` (1 = headline + divisions, 2 = food + subgroups).

The fixest engine (stage 3) is the one being developed. The custom engine
(stage 4) is kept so the appendix tables reproduce exactly; both give the same
baseline estimates (for food at h = 3: STY 1.09%, TY 0.53%, torrential 0.36%,
intense 0.23%).

## Inputs given as files (not rebuilt by code)

- `est_inputs/cpi_main.csv`, `cpi_food.csv`: regional CPI levels from PSA OpenStat
  (copies of `all_cpi_panel.csv` and `food_decomp_panel.csv`).
- `est_inputs/weights_hdl.csv`, `weights_food.csv`: 2018 basket weights (PSA),
  headline divisions and food subgroups.
- `est_inputs/catalog_cpi_*.csv`: labels, written by `R/03_estimation/0_cpi_catalogs.R`.
- `est_inputs/phl_foodcpi_clevel.xlsx`: national food CPI (parked 2012–2015 checks only).

## Raw data (not in the repository)

Put them under `data/raw/` (ignored by git).

| Folder | Contents | Source |
| --- | --- | --- |
| `best_track/ibtracs/ibtracs_all.csv` | IBTrACS v04, all basins | NOAA NCEI |
| `best_track/xuetal/Xu et al Western Pacific.csv` | ML-reconstructed TC wind radii | Xu et al. (2024), source link to fill in |
| `imerg_recip/` | IMERG half-hourly (GPM_3IMERGHH v07), ~438,000 files | NASA GES DISC, via `R/02_rain/DL_download_imerg.R` (needs an Earthdata `_netrc` and the URL list `gpm_imerg.txt`) |
| `flood/` | Project NOAH flood hazard maps, 5/25/100-yr (~19 GB) | via `DL_download_flood_data.R` then `DL_extract_flood_zip.R` |
| `pop/ghs_pop_<year>.tif` | GHS-POP 2000–2020 | JRC GHSL |
| `shp/` | Philippine regional boundaries (`shp cut`, `shapefile`) | to fill in |

Order for the rain stage on a fresh machine: `DL_download_imerg.R`,
`DL_download_flood_data.R`, `DL_extract_flood_zip.R`, then `run_rain.R` stages A–B,
then `0_flood_filter.R` (needs the grid from stage B), then `run_rain.R` again for C–D.
