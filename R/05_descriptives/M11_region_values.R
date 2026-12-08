# =============================================================================
# M11_region_values.R - the panel values behind M3/M4 and M7/M8, by region
#   wind month: wind_max (m/s) and its class (WIND_CLASSES)
#   rain month: RAIN_VAR (mm) and its class (RAIN_CLASSES)
# Regions from north to south. Outputs: M11_<yyyymm>_wind_values.csv/.tex,
# M11_<yyyymm>_rain_values.csv/.tex (booktabs).
# =============================================================================

MW <- if (exists("MONTH_WIND")) MONTH_WIND else MONTH
MR <- if (exists("MONTH_RAIN")) MONTH_RAIN else MONTH

reg <- ph_regions()
s2 <- sf_use_s2(); suppressMessages(sf_use_s2(FALSE))
reg_lat <- data.table(region = reg$region,
                      lat = suppressWarnings(st_coordinates(st_point_on_surface(reg)))[, 2])
suppressMessages(sf_use_s2(s2))

values_table <- function(mo, panel_file, var, classes, unit, kind) {
  m  <- region_month(panel_file, var, ev = mo)
  dt <- data.table(region = m$region, value = m$value)
  dt[, class := as.character(to_class(value, classes))]
  dt <- merge(dt, reg_lat, by = "region")
  setorder(dt, -lat)
  trks <- vapply(month_storms(mo), function(i) storm_track(i)$label, "")

  tag <- sprintf("M11_%s_%s_values", month_tag(mo), kind)
  fwrite(dt[, .(region, value = round(value, 1), class)], file.path(FIG_DIR, paste0(tag, ".csv")))

  fmt <- if (unit == "mm") "%.0f" else "%.1f"
  rows <- dt[, sprintf("%s & %s & %s \\\\", region,
                       ifelse(value > 0, sprintf(fmt, value), "--"),
                       ifelse(class == "None", "--", class))]
  what <- if (kind == "wind") "Peak wind" else "Maximum 24-h rainfall"
  L <- c("\\begin{table}[!htbp]", "\\centering",
         sprintf("\\caption{%s by region, %s}", what, month_lab_m(mo)),
         sprintf("\\label{tab:%s}", tag), "\\small",
         "\\begin{tabular}{lcc}", "\\toprule",
         sprintf("Region & %s (%s) & Class \\\\", what, unit), "\\midrule", rows,
         "\\bottomrule", "\\end{tabular}", "", "\\smallskip",
         "\\begin{minipage}{0.9\\linewidth}\\footnotesize",
         sprintf("\\textit{Notes:} Region-month values of the %s panel, %s (%s). Regions from north to south. Below: %s under %g %s; --: none.",
                 kind, month_lab_m(mo), paste(trks, collapse = ", "),
                 if (kind == "wind") "storm wind" else "TC rain", classes$breaks[1], unit),
         "\\end{minipage}", "\\end{table}")
  writeLines(L, file.path(FIG_DIR, paste0(tag, ".tex")))
  register_figures(paste0(tag, "_table"),
                   sprintf("Table (CSV + LaTeX): %s by region and its class, %s panel, %s (%s).",
                           tolower(what), kind, month_lab_m(mo), paste(trks, collapse = ", ")))
  cat(sprintf("\n%s, %s (%s):\n", what, month_lab_m(mo), paste(trks, collapse = ", ")))
  print(dt[, .(region, value = round(value, 1), class)])
}

values_table(MW, PANEL_WIND, "wind_max", WIND_CLASSES, "m/s", "wind")
values_table(MR, PANEL_RAIN, RAIN_VAR,   RAIN_CLASSES, "mm",  "rain")
