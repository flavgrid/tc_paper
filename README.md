# Tropical cyclones, heavy rainfall and regional CPI in the Philippines

Code for the paper. 17 regions, monthly, from 2000 to the end month set in
`config_data.R` (2000–2024 in the submitted version). Distributed-lag panel with 12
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

## Updating the data (new months, new IBTrACS, new IMERG)

Everything that depends on the data vintage is in **`config_data.R`**: the sample
end (`SAMPLE`), the IBTrACS version, the CPI geography and the IMERG settings.

1. Set `SAMPLE$LY` / `SAMPLE$LP` in `config_data.R` (now 2026 / 11).
2. On your machine, `source("update_data.R")`. It runs, each one idempotent:
   - `R/00_data/DL_ibtracs.R`: downloads `ibtracs.ALL.list.<version>.csv` from NCEI
     when the server copy is newer than yours (old copy kept in `archive/`), and
     warns if NCEI has released a newer version than the one in the config.
   - `R/00_data/DL_cpi_psa.R`: pulls the regional CPI from the PSA OpenStat API
     (no manual export), writes `est_inputs/cpi_main.csv`, `cpi_food.csv`,
     `weights_hdl.csv`, `weights_food.csv` in the same layout as before, and
     prints the revisions against the previous files. Re-pulls a table only when
     PSA's "updated" stamp changes.
   - `R/00_data/DL_imerg.R`: finds the IMERG half-hourly granules in NASA's CMR
     catalogue and downloads the missing ones (no URL list to export by hand).
     Months not yet in IMERG Final are filled with the Late run if
     `IMERG$late_fill`; the next runs replace them with Final files as NASA
     publishes them.
   
   It ends with a status table: how far each source goes, and whether it
   covers `SAMPLE` (also saved to `data/raw/_data_status.csv`).
3. In `run_all.R` set `wind` and `rain` to `TRUE`, then `source("run_all.R")`.
   The rain build only recomputes the months whose tracks or IMERG files
   changed (a fingerprint per month in `_month_inputs.csv` next to the monthly
   grids); the wind build reruns when the tracks change.

### PSA geography: 17 or 18 regions

PSA's tables in the old geographic code (17 regions, the paper's) stop in
December 2025. The tables that go further use the new code, where the Negros
Island Region (NIR) is a region of its own, taken from Western Visayas (Negros
Occidental, Bacolod) and Central Visayas (Negros Oriental, Siquijor).
`DL_cpi_psa.R` builds both under `data/generated/cpi/`:

- `old17`: PSA's old-geography series up to December 2025, then extended by
  re-aggregating the new provincial indices into the old borders with PSA's
  2018 weights and chain-linking at December 2025. On 2018–2025 this
  re-aggregation reproduces PSA's published old-geography index to within
  0.05 index points (rounding), for headline, food, cereals and housing;
  the script re-checks this at every run (`checks.csv`).
- `new18`: PSA's new geography from 2000. Using it needs an 18-region
  shapefile for the wind and rain shocks (`REGION` in `run_wind.R` / `run_rain.R`).

`CPI$geography` picks the one copied to `est_inputs/`.

### Things to know

- IMERG Final lags: in December 2026 it ends in September 2025. Late-run files
  are not gauge-calibrated; `data/raw/imerg_coverage.csv` says which months use
  them. Set `IMERG$late_fill <- FALSE` to use Final only (then end the sample
  where Final ends).
- The most recent IBTrACS storms are provisional and get revised in later
  releases; rerunning `update_data.R` picks up the revisions, and the builds
  redo the affected months.
- Population weights use the nearest GHS-POP epoch (2020 for 2018 onwards).
- Earthdata login for IMERG: `%USERPROFILE%/_netrc` with
  `machine urs.earthdata.nasa.gov login <user> password <password>`.

## Pipeline

| Stage | Script(s) | Reads | Writes |
| --- | --- | --- | --- |
| 1. Wind shocks | `R/01_wind/run_wind.R` (stages A, B, C + `fn-&-*.R`) | IBTrACS, Xu et al. tracks, shapefiles, GHS-POP | `est_inputs/panel_wind.csv`, `wind_catalog.csv` |
| 2. Rain shocks + non-TC rain control | `R/02_rain/run_rain.R` (stages A–D + `fn-&-rain.R`) | IBTrACS, IMERG half-hourly, flood maps, shapefiles, GHS-POP | `est_inputs/panel_rain.csv`, `rain_catalog.csv`, `panel_control.RDS`, `catalog_control.csv` |
| 3. fixest engine | `R/03_estimation/hdl_est.R`, `fd_est.R`, `event_checks.R` | `est_inputs/` | `output/paper/irf_rustic.pdf`, `IC_ov.pdf`, `figest_contrib.pdf`, `figest_contribf2.pdf`, `contrib_ev.pdf`, …; `output/estimation/` |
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

- `est_inputs/cpi_main.csv`, `cpi_food.csv`: regional CPI levels from PSA OpenStat,
  written by `R/00_data/DL_cpi_psa.R` (formerly copies of `all_cpi_panel.csv` and
  `food_decomp_panel.csv`).
- `est_inputs/weights_hdl.csv`, `weights_food.csv`: 2018 basket weights (PSA),
  headline divisions and food subgroups, written by the same script.
- `est_inputs/catalog_cpi_*.csv`: labels, written by `R/03_estimation/0_cpi_catalogs.R`.
- `est_inputs/phl_foodcpi_clevel.xlsx`: national food CPI (parked 2012–2015 checks only).

## Raw data (not in the repository)

Put them under `data/raw/` (ignored by git).

| Folder | Contents | Source |
| --- | --- | --- |
| `best_track/ibtracs/ibtracs.ALL.list.v04r01.csv` | IBTrACS, all basins | NOAA NCEI, via `R/00_data/DL_ibtracs.R` |
| `best_track/xuetal/Xu et al Western Pacific.csv` | ML-reconstructed TC wind radii | Xu et al. (2024), source link to fill in |
| `imerg_recip/` | IMERG half-hourly (GPM_3IMERGHH v07, Late run for recent months), ~470,000 files | NASA GES DISC, via `R/00_data/DL_imerg.R` (needs an Earthdata `_netrc`) |
| `cpi_psa/` | raw PSA OpenStat pulls | via `R/00_data/DL_cpi_psa.R` |
| `flood/` | Project NOAH flood hazard maps, 5/25/100-yr (~19 GB) | via `DL_download_flood_data.R` then `DL_extract_flood_zip.R` |
| `pop/ghs_pop_<year>.tif` | GHS-POP 2000–2020 | JRC GHSL |
| `shp/` | Philippine regional boundaries (`shp cut`, `shapefile`) | to fill in |

Order for the rain stage on a fresh machine: `update_data.R` (IMERG),
`DL_download_flood_data.R`, `DL_extract_flood_zip.R`, then `run_rain.R` stages A–B,
then `0_flood_filter.R` (needs the grid from stage B), then `run_rain.R` again for C–D.
