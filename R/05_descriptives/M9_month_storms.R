# =============================================================================
# M9_month_storms.R - every West Pacific storm active during MONTH, and what it
# did to the Philippines.
#   active      at least one IBTrACS fix in the month (WP basin)
#   PAR         at least one fix inside the PAR (any date)
#   wind panel  month the wind panel assigns the storm to (its peak), if any
#   wind field  modelled wind > 0 at >= 1 Philippine grid point: peak there (m/s)
#   rain field  TC rain > 0 at >= 1 Philippine grid point (IMERG within
#               RAIN_RADIUS_KM of its centre, whole passage): max 24-h total (mm)
# Outputs: M9_<yyyymm>_storms.csv / .tex (booktabs), printed summary.
# =============================================================================
# Run for the wind month and the rain month (once if they are the same).

run_m9 <- function(MO) {

  m_start <- as.POSIXct(sprintf("%d-%02d-01", MO$year, MO$month), tz = "UTC")
  m_end   <- seq(m_start, by = "1 month", length.out = 2)[2]

  ibt <- fread(IBTRACS_CSV, select = c("SID", "BASIN", "SEASON", "NAME", "ISO_TIME", "LAT", "LON", "USA_WIND"))
  ibt <- ibt[BASIN == "WP"]
  ibt[, `:=`(lat = suppressWarnings(as.numeric(LAT)), lon = suppressWarnings(as.numeric(LON)),
             w = suppressWarnings(as.numeric(USA_WIND)), t = as.POSIXct(ISO_TIME, tz = "UTC"))]
  ibt <- ibt[!is.na(lat) & !is.na(lon) & !is.na(t)]
  ibt[lon < 0, lon := lon + 360]
  active <- ibt[t >= m_start & t < m_end, unique(SID)]
  if (!length(active)) stop("No West Pacific storm active in ", month_lab_m(MO))
  ibt <- ibt[SID %in% active]

  # PAR (planar test)
  pts <- st_as_sf(ibt, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
  ibt[, in_par := suppressMessages(lengths(st_intersects(pts, par_sf())) > 0)]
  suppressMessages(sf_use_s2(s2))

  tab <- ibt[, .(name     = tools::toTitleCase(tolower(NAME[1])),
                 first    = format(min(t), "%d %b"), last = format(max(t), "%d %b"),
                 peak_ms  = round(max(w, na.rm = TRUE) * 0.5144, 1),
                 par      = any(in_par)), by = SID]
  tab[!is.finite(peak_ms), peak_ms := NA]

  # wind panel month
  sd <- fread(STORM_CSV)
  pm <- unique(sd[, .(SID = id, panel_month = sprintf("%d-%02d", year, month))], by = "SID")
  tab <- merge(tab, pm, by = "SID", all.x = TRUE)

  # wind and rain fields over the Philippines
  storml  <- readRDS(WIND_RDS)
  bt_ids  <- unique(fread(BT_RAIN, select = "id")$id)
  tab[, `:=`(wind_land = NA_real_, rain_land = NA_real_)]
  for (i in seq_len(nrow(tab))) {
    sid <- tab$SID[i]
    trk <- storm_track(sid)
    if (sid %in% names(storml)) {
      f <- event_wind_field(trk)
      tab$wind_land[i] <- max(f[!is.na(region), value])
    }
    if (sid %in% bt_ids) {
      f <- event_rain_field(trk)
      tab$rain_land[i] <- max(f[!is.na(region), value])
    }
  }
  tab[, `:=`(wind_field = !is.na(wind_land) & wind_land > 0,
             rain_field = !is.na(rain_land) & rain_land > 0)]
  setorder(tab, first)
  fwrite(tab, file.path(FIG_DIR, sprintf("M9_%s_storms.csv", month_tag(MO))))

  cat(sprintf("\n%s: %d West Pacific storms active, %d entered the PAR, %d with a wind field over the Philippines, %d with a rain field\n",
              month_lab_m(MO), nrow(tab), sum(tab$par), sum(tab$wind_field), sum(tab$rain_field)))
  print(tab[, .(name, SID, first, last, peak_ms, par, panel_month,
                wind_land = round(wind_land, 1), rain_land = round(rain_land))])

  # LaTeX (booktabs)
  yn  <- function(x) ifelse(x, "Yes", "No")
  num <- function(x, d) ifelse(is.na(x) | x <= 0, "--", formatC(x, format = "f", digits = d))
  rows <- tab[, sprintf("%s & %s--%s & %s & %s & %s & %s & %s \\\\",
                        name, first, last, num(peak_ms, 1), yn(par),
                        ifelse(is.na(panel_month), "--", panel_month),
                        num(wind_land, 1), num(rain_land, 0))]
  L <- c("\\begin{table}[!htbp]", "\\centering",
         sprintf("\\caption{Tropical cyclones of the western North Pacific, %s}", month_lab_m(MO)),
         sprintf("\\label{tab:storms_%s}", month_tag(MO)), "\\small",
         "\\begin{tabular}{lcccccc}", "\\toprule",
         "Storm & Active & Peak wind & Entered & Wind panel & Peak wind & Max 24-h rain \\\\",
         " & & (m/s) & PAR & month & on land (m/s) & on land (mm) \\\\",
         "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "", "\\smallskip",
         "\\begin{minipage}{0.95\\linewidth}\\footnotesize",
         sprintf(paste("\\textit{Notes:} Storms with at least one IBTrACS fix in the western North Pacific in %s.",
                       "Active: first and last fix (UTC, whole lifetime). Peak wind: lifetime maximum of the best track",
                       "(1-min, JTWC). Wind panel month: month the storm is assigned to in the wind panel (month of its peak",
                       "near the Philippines). On land: maximum over Philippine grid points of the modelled wind footprint",
                       "and of the 24-h IMERG rainfall within %d km of the storm centre; -- when the storm produced none."),
                 month_lab_m(MO), RAIN_RADIUS_KM),
         "\\end{minipage}", "\\end{table}")
  writeLines(L, file.path(FIG_DIR, sprintf("M9_%s_storms.tex", month_tag(MO))))
  register_figures(sprintf("M9_%s_storms_table", month_tag(MO)),
                   sprintf("Table (CSV + LaTeX): West Pacific storms active in %s, whether each entered the PAR, its wind-panel month, and its peak wind and maximum 24-h rain over the Philippines.", month_lab_m(MO)))

}

months <- unique(Filter(Negate(is.null), list(
  if (exists("MONTH_WIND")) MONTH_WIND[c("year", "month")],
  if (exists("MONTH_RAIN")) MONTH_RAIN[c("year", "month")])))
if (!length(months)) months <- list(MONTH[c("year", "month")])
for (mo in months) run_m9(mo)
