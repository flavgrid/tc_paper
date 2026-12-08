# =============================================================================
# F8_wind_rain_cross.R - wind and rain classes of the same region-month
#   F8a_given_wind  for each wind class, the distribution of rain classes
#   F8b_given_rain  for each rain class, the distribution of wind classes
#   F8_given        both side by side
#   F8_cross        heatmap of the joint counts (row shares in brackets)
#   F8_cross.tex    LaTeX table: counts, share of the wind row, share of the rain column
# Strong wind almost always comes with heavy rain; heavy rain often comes
# without strong wind. Classes: CROSS (runner); region-month panel values.
# =============================================================================

d <- cross_panel()
if (!isTRUE(CROSS$include_none_none)) d <- d[!(wcls == "None" & rcls == "None")]
ct <- d[, .N, by = .(wcls, rcls)][CJ(wcls = factor(levels(d$wcls), levels = levels(d$wcls)),
                                     rcls = factor(levels(d$rcls), levels = levels(d$rcls))),
                                  on = .(wcls, rcls)]
ct[is.na(N), N := 0L]
ct[, `:=`(row_share = N / sum(N)), by = wcls]
ct[, `:=`(col_share = N / sum(N)), by = rcls]
ct[is.nan(row_share), row_share := 0]; ct[is.nan(col_share), col_share := 0]
fwrite(ct, file.path(FIG_DIR, "F8_cross.csv"))

sample_txt <- sprintf("region-months %d-%d%s", FY, LY,
                      if (isTRUE(CROSS$include_none_none)) "" else " with some TC wind or TC rain")

# -- conditional bars ------------------------------------------------------------------
given_plot <- function(version, by) {
  if (by == "wind") {
    x <- "wcls"; fl <- "rcls"; cols <- cross_colours(version, CROSS$rain, RAIN_SCALE, CROSS$rain_below)
    xl <- "Wind class of the region-month"; leg <- "Rain class"
  } else {
    x <- "rcls"; fl <- "wcls"; cols <- cross_colours(version, CROSS$wind, WIND_SCALE, CROSS$wind_below)
    xl <- "Rain class of the region-month"; leg <- "Wind class"
  }
  n <- ct[, .(n = sum(N)), by = x][n > 0]
  dd <- ct[get(x) %in% n[[x]]]                        # classes with no region-month: no bar
  ggplot(dd, aes(.data[[x]], N, fill = .data[[fl]])) +
    geom_col(position = "fill", width = 0.75, colour = "grey40", linewidth = 0.15) +
    geom_text(data = n, aes(.data[[x]], 1, label = paste0("n=", format(n, big.mark = ","))),
              inherit.aes = FALSE, vjust = -0.4, size = 2.8) +
    scale_fill_manual(values = cols, name = leg, drop = FALSE) +
    scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.07))) +
    labs(x = xl, y = "Share of region-months") +
    theme_fig() +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank()) +
    guides(fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5))
}
for (by in c("wind", "rain")) {
  tag <- if (by == "wind") "F8a_given_wind" else "F8b_given_rain"
  save_versions(setNames(lapply(CROSS$versions, function(v) given_plot(v, by)), CROSS$versions),
                tag, CROSS$width_single, CROSS$height,
                desc = sprintf(if (by == "wind")
                  "For each wind class of the region-month (peak wind, wind panel), the share of region-months in each rain class (maximum 24-h TC rainfall, %s, rain panel); %s. n: region-months per wind class."
                  else "For each rain class of the region-month (maximum 24-h TC rainfall, %s, rain panel), the share of region-months in each wind class (peak wind, wind panel); %s. n: region-months per rain class.",
                  RAIN_VAR, sample_txt))
}
save_versions(setNames(lapply(CROSS$versions, function(v)
                combine_row(list(given_plot(v, "wind") + labs(tag = "a"), given_plot(v, "rain") + labs(tag = "b")))),
                CROSS$versions),
              "F8_given", CROSS$width_single * 2, CROSS$height,
              desc = "F8a and F8b side by side.")

# -- heatmap -----------------------------------------------------------------------------
cross_heat <- function(version) {
  ggplot(ct, aes(rcls, wcls, fill = row_share)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%s\n(%.0f%%)", format(N, big.mark = ","), 100 * row_share)), size = 2.9) +
    scale_fill_gradient(low = "white", high = if (version == "colour") "#5a4e8c" else "grey30",
                        labels = scales::percent, name = "Share of the wind row") +
    scale_y_discrete(limits = rev) +
    labs(x = "Rain class", y = "Wind class") +
    theme_fig() + theme(panel.grid = element_blank()) + legend_bar()
}
save_versions(setNames(lapply(CROSS$versions, cross_heat), CROSS$versions),
              "F8_cross", CROSS$width_single, CROSS$height + 1,
              desc = sprintf("Region-months by wind class (rows) and rain class (columns), %s: counts and, in brackets, share of the wind row.", sample_txt))

# -- LaTeX table -------------------------------------------------------------------------
wl <- levels(ct$wcls); rl <- levels(ct$rcls)
cell <- function(w, r) { x <- ct[wcls == w & rcls == r]
  if (isTRUE(CROSS$table_shares))
    sprintf("%s \\scriptsize(%.0f / %.0f)", format(x$N, big.mark = ","), 100 * x$row_share, 100 * x$col_share)
  else format(x$N, big.mark = ",") }
rows <- vapply(wl, function(w) paste0(w, " & ", paste(vapply(rl, function(r) cell(w, r), ""), collapse = " & "),
                                      " & ", format(ct[wcls == w, sum(N)], big.mark = ","), " \\\\"), "")
L <- c("\\begin{table}[!htbp]", "\\centering",
       "\\caption{Wind and rain classes of the same region-month}", "\\label{tab:cross}",
       "\\small", "\\setlength{\\tabcolsep}{4pt}",
       sprintf("\\begin{tabular}{l%sc}", strrep("c", length(rl))), "\\toprule",
       sprintf(" & \\multicolumn{%d}{c}{Rain class} & \\\\", length(rl)),
       sprintf("\\cmidrule(lr){2-%d}", length(rl) + 1),
       paste0("Wind class & ", paste(rl, collapse = " & "), " & Total \\\\"), "\\midrule", rows,
       "\\midrule",
       paste0("Total & ", paste(vapply(rl, function(r) format(ct[rcls == r, sum(N)], big.mark = ","), ""), collapse = " & "),
              " & ", format(sum(ct$N), big.mark = ","), " \\\\"),
       "\\bottomrule", "\\end{tabular}", "", "\\smallskip",
       "\\begin{minipage}{0.95\\linewidth}\\footnotesize",
       sprintf(paste("\\textit{Notes:} %s. Each cell: number of region-months%s.",
                     "Wind: region-month peak wind (%s at %s m/s; %s: storm wind",
                     "under %g m/s). Rain: region-month maximum 24-h TC rainfall (%s at %s mm; %s: under %g mm)."),
               paste0(toupper(substr(sample_txt, 1, 1)), substring(sample_txt, 2)),
               if (isTRUE(CROSS$table_shares)) ", and in brackets the share of its wind row / of its rain column (\\%)" else "",
               paste(CROSS$wind$labels, collapse = ", "), paste(CROSS$wind$breaks, collapse = " / "),
               CROSS$wind_below, CROSS$wind$breaks[1],
               paste(CROSS$rain$labels, collapse = ", "), paste(CROSS$rain$breaks, collapse = " / "),
               CROSS$rain_below, CROSS$rain$breaks[1]),
       "\\end{minipage}", "\\end{table}")
writeLines(L, file.path(FIG_DIR, "F8_cross.tex"))
register_figures("F8_cross_table", sprintf("Table (CSV + LaTeX): wind class x rain class of the same region-month, %s; counts with row and column shares.", sample_txt))

cat("\nShare of each wind class's region-months in each rain class (rows sum to 100%):\n")
print(dcast(ct, wcls ~ rcls, value.var = "row_share")[, lapply(.SD, function(x) if (is.numeric(x)) round(100 * x) else x)])
cat("\nShare of each rain class's region-months in each wind class (columns sum to 100%):\n")
print(dcast(ct, wcls ~ rcls, value.var = "col_share")[, lapply(.SD, function(x) if (is.numeric(x)) round(100 * x) else x)])
