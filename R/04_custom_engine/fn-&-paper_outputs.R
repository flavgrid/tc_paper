# ============================================================================
# fn-&-paper_outputs.R
# ----------------------------------------------------------------------------
# Paper-ready outputs built from the results_<tag>.rds files of run_spec().
# Nothing is re-estimated here.
#
#   tidy_irf()              one long data.frame (pw + cl) + sample stats
#   plot_paper_irf()        IRF figure: no titles, facet strips, % units,
#                           several specs overlaid (e.g. food vs headline)
#   plot_category_effects() effect at ONE horizon across CPI categories
#   latex_irf_table()       booktabs table, 3 layouts (side / stacked / long)
#   save_paper_fig()        cairo_pdf export at journal sizes
#
# LaTeX preamble needed:  \usepackage{booktabs, threeparttable, amssymb}
# ============================================================================

library(ggplot2)

# -- Labels -------------------------------------------------------------------
SHOCK_LABELS <- c(
  w_cat_TS         = "Tropical storm",
  w_cat_STS        = "Severe tropical storm",
  w_cat_TY         = "Typhoon",
  w_cat_STY        = "Super typhoon",
  r_cat_moderate   = "Moderate rainfall",
  r_cat_heavy      = "Heavy rainfall",
  r_cat_intense    = "Intense rainfall",
  r_cat_torrential = "Torrential rainfall"
)

# short versions for table column headers
SHOCK_SHORT <- c(
  w_cat_TS = "TS", w_cat_STS = "STS", w_cat_TY = "TY", w_cat_STY = "STY",
  r_cat_moderate = "Moderate", r_cat_heavy = "Heavy",
  r_cat_intense = "Intense", r_cat_torrential = "Torrential"
)

GROUP_LABELS <- c(w_ = "Wind", r_ = "Rainfall")

# darker than WIND_RAIN_COLOURS so lines survive printing
PAPER_GROUP_COLOURS  <- c(w_ = "#B03A2E", r_ = "#2E6DA4")
PAPER_SERIES_COLOURS <- c("#1F3A5F", "grey50", "#B03A2E", "#4D9221")
PAPER_SERIES_LTY     <- c("solid", "dashed", "dotdash", "longdash")

BASELINE_BLOCKS <- c("w_cat_TY", "w_cat_STY", "r_cat_intense", "r_cat_torrential")

block_group <- function(b) {
  g <- vapply(b, function(x) {
    hit <- names(GROUP_LABELS)[startsWith(x, names(GROUP_LABELS))]
    if (length(hit)) hit[1] else "other"
  }, character(1))
  unname(g)
}

# ----------------------------------------------------------------------------
# tidy_irf(): pw and cl estimates of one run in long format
#   attr(, "stats"): n, regions, months, r2 (overall), r2_within, max_lag
# ----------------------------------------------------------------------------
#   cl_start: NULL keeps run_spec's cumulative sums, which start at the FIRST
#             lag in the model (h = -3 if leads are included). 0 restarts them
#             at h = 0 (SEs recomputed from the full covariance); rows with
#             h < cl_start are then dropped from the cumulative part.
tidy_irf <- function(tag, SAVE_DIR = OUT_DIR, se = "dk", cl_start = NULL) {
  f <- file.path(SAVE_DIR, paste0("results_", tag, ".rds"))
  if (!file.exists(f)) stop("no results file: ", f)
  itp <- readRDS(f)
  if (!se %in% names(itp$ci_as_SEs_pw))
    stop("SE type '", se, "' not stored in ", basename(f), " (has: ",
         paste(names(itp$ci_as_SEs_pw), collapse = ", "), ")")

  mk <- function(df, ci, type)
    data.frame(tag = tag, type = type, block = df$block, h = df$h,
               coeff = df$coeff, se = ci[[se]]$se, p = ci[[se]]$p,
               stringsAsFactors = FALSE)
  cl <- mk(itp$irfs_cumule, itp$ci_as_SEs_cum, "cl")
  if (!is.null(cl_start)) {
    if (identical(itp$method, "lp"))
      stop("cl_start does not apply to LP results: cumulative LP effects are estimated directly")
    V   <- itp$SEs$V_and_SEs[[se]][[1]]
    pw  <- itp$irfs_single
    R   <- matrix(0, nrow(pw), ncol(V))
    for (b in unique(pw$block)) {
      idx <- which(pw$block == b & pw$h >= cl_start)
      for (j in seq_along(idx)) R[idx[j], idx[seq_len(j)]] <- 1
    }
    keep <- rowSums(R) > 0
    cl$coeff[keep] <- as.numeric(R[keep, ] %*% itp$beta)
    cl$se[keep]    <- sqrt(pmax(rowSums((R[keep, , drop = FALSE] %*% V) * R[keep, , drop = FALSE]), 0))
    cl$p[keep]     <- 2 * pnorm(-abs(cl$coeff[keep] / cl$se[keep]))
    cl <- cl[keep, ]
  }
  out <- rbind(mk(itp$irfs_single, itp$ci_as_SEs_pw, "pw"), cl)

  y  <- as.numeric(itp$y)
  yf <- as.numeric(itp$y_fwl)
  e  <- as.numeric(itp$e_hat)
  attr(out, "stats") <- list(
    n         = length(y),
    regions   = length(unique(itp$ids$region_id)),
    months    = length(unique(itp$ids$date)),
    r2        = 1 - sum(e^2) / sum((y - mean(y))^2),
    r2_within = 1 - sum(e^2) / sum(yf^2),
    max_lag   = max(itp$irfs_single$h),
    min_lag   = min(itp$irfs_single$h)
  )
  out
}

load_tags <- function(tags, SAVE_DIR, se, cl_start = NULL) {
  if (is.null(names(tags))) names(tags) <- tags
  lapply(tags, tidy_irf, SAVE_DIR = SAVE_DIR, se = se, cl_start = cl_start)
}

# ----------------------------------------------------------------------------
# theme_paper(): no titles, light y-grid, bold left strip labels
# ----------------------------------------------------------------------------
theme_paper <- function(base_size = 10, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(strip.background   = element_blank(),
          strip.text         = element_text(face = "bold", hjust = 0,
                                            size = base_size,
                                            margin = margin(0, 0, 4, 0)),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          axis.line          = element_blank(),
          axis.ticks         = element_line(colour = "grey40", linewidth = 0.3),
          axis.ticks.y       = element_blank(),
          axis.text          = element_text(colour = "grey20", size = base_size - 1),
          axis.title         = element_text(colour = "grey10", size = base_size - 0.5),
          legend.position    = "bottom",
          legend.title       = element_blank(),
          legend.key.width   = unit(2, "lines"),
          legend.text        = element_text(size = base_size - 1),
          legend.margin      = margin(0, 0, 0, 0),
          panel.spacing.x    = unit(1.1, "lines"),
          panel.spacing.y    = unit(0.9, "lines"),
          plot.margin        = margin(4, 8, 2, 4))
}

# ----------------------------------------------------------------------------
# plot_paper_irf()
#   tags        named vector, names = legend entries:
#               c(Food = "baseline_cat_1_1_12_seas", Headline = "baseline_cat_0_12_seas")
#               one tag   -> coloured by wind / rain, no legend
#               2+ tags   -> coloured by spec, legend at the bottom
#   blocks      which shocks, in panel order
#   type        "cl" (cumulative, price level) or "pw" (monthly inflation)
#   inner_level e.g. 0.68 adds a darker inner band (best with one tag)
#   bands_for   which tags get a band (default: all); others get a line only
#   scale       100 -> percent / percentage points
# ----------------------------------------------------------------------------
plot_paper_irf <- function(tags,
                           blocks       = BASELINE_BLOCKS,
                           type         = "cl",
                           se           = "dk",
                           level        = 0.95,
                           inner_level  = NULL,
                           bands_for    = NULL,
                           scale        = 100,
                           h_max        = NULL,
                           ncol         = 2,
                           block_labels = SHOCK_LABELS,
                           ylab         = NULL,
                           ylim         = NULL,
                           band_alpha   = 0.2,
                           line_width   = 0.6,
                           base_size    = 10,
                           cl_start     = NULL,
                           SAVE_DIR     = OUT_DIR) {

  type <- match.arg(type, c("cl", "pw"))
  td   <- load_tags(tags, SAVE_DIR, se, cl_start)
  ser  <- names(td)
  z    <- qnorm(1 - (1 - level) / 2)

  d <- do.call(rbind, lapply(ser, function(s) cbind(series = s, td[[s]])))
  d <- d[d$type == type & d$block %in% blocks, ]
  miss <- setdiff(blocks, d$block)
  if (length(miss)) stop("block(s) not in results: ", paste(miss, collapse = ", "))
  if (!is.null(h_max)) d <- d[d$h <= h_max, ]

  d$coeff <- d$coeff * scale
  d$se    <- d$se * scale
  d$lo    <- d$coeff - z * d$se
  d$hi    <- d$coeff + z * d$se
  if (!is.null(inner_level)) {
    zi     <- qnorm(1 - (1 - inner_level) / 2)
    d$lo_i <- d$coeff - zi * d$se
    d$hi_i <- d$coeff + zi * d$se
  }

  lab <- ifelse(d$block %in% names(block_labels), block_labels[d$block], d$block)
  lev <- ifelse(blocks %in% names(block_labels), block_labels[blocks], blocks)
  d$panel  <- factor(lab, levels = lev)
  d$series <- factor(d$series, levels = ser)

  single <- length(ser) == 1
  if (single) {
    d$key    <- block_group(d$block)
    col_vals <- PAPER_GROUP_COLOURS
    lty_vals <- c(w_ = "solid", r_ = "solid", other = "solid")
    col_vals <- c(col_vals, other = "grey20")
  } else {
    d$key    <- d$series
    col_vals <- setNames(rep_len(PAPER_SERIES_COLOURS, length(ser)), ser)
    lty_vals <- setNames(rep_len(PAPER_SERIES_LTY,     length(ser)), ser)
  }

  if (is.null(bands_for)) bands_for <- ser
  db <- d[d$series %in% bands_for, ]

  if (is.null(ylab)) {
    unit <- if (scale == 100) " (%)" else ""
    ylab <- if (type == "cl") paste0("Cumulative effect on price level", unit)
            else paste0("Effect on monthly inflation", if (scale == 100) " (pp)" else "")
  }

  hmax <- max(d$h); hmin <- min(d$h)
  step <- if (hmax - hmin <= 8) 1 else 2
  brks <- sort(unique(c(rev(seq(0, hmin, by = -step)), seq(0, hmax, by = step))))
  p <- ggplot(d, aes(h, coeff)) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    (if (hmin < 0) geom_vline(xintercept = -0.5, colour = "grey60",
                              linewidth = 0.3, linetype = "dashed")) +
    geom_ribbon(data = db, aes(ymin = lo, ymax = hi, fill = key, group = series),
                alpha = band_alpha, colour = NA)
  if (!is.null(inner_level))
    p <- p + geom_ribbon(data = db, aes(ymin = lo_i, ymax = hi_i, fill = key, group = series),
                         alpha = band_alpha * 1.6, colour = NA)
  p <- p +
    geom_line(aes(colour = key, linetype = key, group = series),
              linewidth = line_width, lineend = "round") +
    facet_wrap(~ panel, ncol = ncol) +
    scale_colour_manual(values = col_vals) +
    scale_fill_manual(values = col_vals,
                      guide = if (setequal(bands_for, ser)) "legend" else "none") +
    scale_linetype_manual(values = lty_vals) +
    scale_x_continuous(breaks = brks, expand = expansion(mult = 0.02)) +
    labs(x = if (hmin < 0) "Months relative to shock" else "Months after shock", y = ylab) +
    theme_paper(base_size)

  if (single) p <- p + theme(legend.position = "none")
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  p
}

# ----------------------------------------------------------------------------
# plot_category_effects(): one horizon, many CPI categories (dot + CI)
#   tags      named vector, names = category labels shown on the y-axis
#             (top to bottom in the order given)
#   h         horizon (cumulative effect at h if type = "cl")
#   highlight category names drawn in colour (e.g. "Food")
# ----------------------------------------------------------------------------
plot_category_effects <- function(tags,
                                  blocks       = c("w_cat_STY", "r_cat_torrential"),
                                  h            = 3,
                                  type         = "cl",
                                  se           = "dk",
                                  level        = 0.95,
                                  scale        = 100,
                                  highlight    = NULL,
                                  ncol         = NULL,
                                  block_labels = SHOCK_LABELS,
                                  xlab         = NULL,
                                  base_size    = 10,
                                  cl_start     = NULL,
                                  SAVE_DIR     = OUT_DIR) {

  td <- load_tags(tags, SAVE_DIR, se, cl_start)
  z  <- qnorm(1 - (1 - level) / 2)
  d  <- do.call(rbind, lapply(names(td), function(s) cbind(category = s, td[[s]])))
  d  <- d[d$type == type & d$block %in% blocks & d$h == h, ]
  if (!nrow(d)) stop("nothing to plot at h = ", h)

  d$coeff <- d$coeff * scale
  d$lo    <- d$coeff - z * d$se * scale
  d$hi    <- d$coeff + z * d$se * scale
  d$category <- factor(d$category, levels = rev(names(td)))
  lev <- ifelse(blocks %in% names(block_labels), block_labels[blocks], blocks)
  d$panel <- factor(ifelse(d$block %in% names(block_labels), block_labels[d$block], d$block),
                    levels = lev)
  d$hl <- d$category %in% highlight

  if (is.null(xlab)) {
    xlab <- if (type == "cl")
      sprintf("Cumulative effect on price level after %d month%s%s", h, if (h == 1) "" else "s",
              if (scale == 100) " (%)" else "")
    else sprintf("Effect on monthly inflation, lag %d%s", h, if (scale == 100) " (pp)" else "")
  }

  ggplot(d, aes(coeff, category, colour = hl)) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.55) +
    geom_point(size = 1.8) +
    facet_wrap(~ panel, ncol = if (is.null(ncol)) length(blocks) else ncol) +
    scale_colour_manual(values = c(`FALSE` = "grey35", `TRUE` = "#B03A2E"), guide = "none") +
    labs(x = xlab, y = NULL) +
    theme_paper(base_size) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
}

# ----------------------------------------------------------------------------
# save_paper_fig(): vector PDF; 6.3in ~ full text width, 3.1in ~ one column
# ----------------------------------------------------------------------------
save_paper_fig <- function(p, file, width = 6.3, height = 4.2, ...) {
  dir <- dirname(file)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  dev <- if (tolower(tools::file_ext(file)) == "pdf" && capabilities("cairo"))
    grDevices::cairo_pdf else NULL
  ggsave(file, p, width = width, height = height, units = "in",
         device = dev, bg = "white", ...)
  invisible(file)
}

# ============================================================================
# LaTeX tables
# ============================================================================
# latex_irf_table()
#   tags      named vector; names = column (or panel) headers
#   blocks    shocks to report
#   horizons  lags (type = "pw") or horizons (type = "cl") to report
#   type      "pw": distributed-lag coefficients (effect on monthly inflation)
#             "cl": cumulative effects (effect on the price level)
#   cum_rows  extra rows with the cumulative sum up to these horizons, e.g. c(6, 12),
#             handy under a truncated pw table (SEs use the full covariance)
#   layout    "side"    columns = tag x shock, rows = horizons (compact, 1 page)
#             "stacked" columns = shocks, Panel A / Panel B = tags
#             "long"    columns = tags, rows = shock x horizon (spec comparisons)
#   stats     any of "n", "regions", "months", "r2", "r2_within"
#   add_rows  named list of character vectors (one entry per tag), placed above
#             the stats, e.g. list("Region FE" = c("\\checkmark", "", ...))
#   notes     extra text appended to the automatic note
#   file      write the .tex there (also returned invisibly as a string)
# ----------------------------------------------------------------------------
latex_irf_table <- function(tags,
                            blocks       = BASELINE_BLOCKS,
                            horizons     = 0:6,
                            type         = "pw",
                            se           = "dk",
                            cum_rows     = NULL,
                            layout       = c("side", "stacked", "long"),
                            scale        = 100,
                            digits       = 3,
                            stars        = c(0.10, 0.05, 0.01),
                            stats        = c("n", "r2"),
                            add_rows     = NULL,
                            number_cols  = FALSE,
                            col_labels   = SHOCK_SHORT,
                            row_labels   = SHOCK_LABELS,
                            caption      = NULL,
                            label        = NULL,
                            notes        = NULL,
                            auto_note    = TRUE,
                            size         = "\\footnotesize",
                            placement    = "htbp",
                            file         = NULL,
                            cl_start     = NULL,
                            SAVE_DIR     = OUT_DIR) {

  layout <- match.arg(layout)
  type   <- match.arg(type, c("pw", "cl"))
  td     <- load_tags(tags, SAVE_DIR, se, cl_start)
  tn     <- names(td)
  nt     <- length(tn)
  esc    <- function(x) gsub("(?<!\\\\)&", "\\\\&", x, perl = TRUE)   # raw & -> \&
  K      <- length(blocks)

  for (s in tn) {
    miss <- setdiff(blocks, td[[s]]$block)
    if (length(miss)) stop("[", s, "] block(s) not in results: ", paste(miss, collapse = ", "))
    ml <- attr(td[[s]], "stats")$max_lag
    if (any(c(horizons, cum_rows) > ml) || any(horizons < attr(td[[s]], "stats")$min_lag))
      warning("[", s, "] horizons outside the estimated lags are left blank")
  }

  # -- cells ----------------------------------------------------------------
  fmt <- function(x) formatC(x * scale, format = "f", digits = digits)
  star_of <- function(p) if (is.na(p)) "" else strrep("*", sum(p < stars))
  cell <- function(s, b, hh, ty) {
    r <- td[[s]][td[[s]]$block == b & td[[s]]$h == hh & td[[s]]$type == ty, ]
    if (nrow(r) != 1) return(c("", ""))
    st <- star_of(r$p)
    c(paste0("$", fmt(r$coeff), if (nchar(st)) paste0("^{", st, "}"), "$"),
      paste0("(", fmt(r$se), ")"))
  }

  # -- row specs ------------------------------------------------------------
  hlab <- function(hh) if (type == "pw") { if (hh < 0) paste("Lead", -hh) else paste("Lag", hh) }
                       else paste0("$h = ", if (hh < 0) "-", abs(hh), "$")
  rows_main <- lapply(horizons, function(hh) list(lab = hlab(hh), ty = type, h = hh))
  rows_cum  <- lapply(cum_rows, function(k)
    list(lab = paste0("Sum, lags 0--", k), ty = "cl", h = k))

  # -- stats ----------------------------------------------------------------
  stat_lab <- c(n = "Observations", regions = "Regions", months = "Months",
                r2 = "$R^2$", r2_within = "Within $R^2$")
  stat_val <- function(s, k) {
    v <- attr(td[[s]], "stats")[[k]]
    if (k %in% c("r2", "r2_within")) formatC(v, format = "f", digits = 3)
    else formatC(v, format = "d", big.mark = ",")
  }

  # -- helpers --------------------------------------------------------------
  ln   <- function(...) paste0(paste(..., sep = " & "), " \\\\")
  mc   <- function(n, x, a = "c") if (n == 1 && a == "c") x else sprintf("\\multicolumn{%d}{%s}{%s}", n, a, x)
  # header row with run-length spans; `keys` decide the runs, `labels` are shown
  spans <- function(keys, labels = keys, offset = 1) {
    r   <- rle(keys)
    end <- cumsum(r$lengths) + offset
    beg <- end - r$lengths + 1
    shown <- labels[beg - offset]
    keep  <- nzchar(shown)
    list(cells = mapply(mc, r$lengths, shown),
         rules = paste(sprintf("\\cmidrule(lr){%d-%d}", beg[keep], end[keep]), collapse = " "))
  }
  grp  <- unname(GROUP_LABELS[block_group(blocks)])
  grp[is.na(grp)] <- ""
  clab <- ifelse(blocks %in% names(col_labels), col_labels[blocks], blocks)
  rlab <- ifelse(blocks %in% names(row_labels), row_labels[blocks], blocks)

  body <- character(0)
  add  <- function(x) body <<- c(body, x)

  # cols: list of (tag, block) for side/stacked; tags for long
  coef_lines <- function(rspec, cols) {
    cs <- lapply(cols, function(cl) cell(cl$s, cl$b, rspec$h, rspec$ty))
    c(ln(rspec$lab, paste(vapply(cs, `[`, "", 1), collapse = " & ")),
      paste0(ln("", paste(vapply(cs, `[`, "", 2), collapse = " & ")), "[2pt]"))
  }
  spanned_stat_lines <- function(tags_here, width) {
    out <- character(0)
    for (nm in names(add_rows))
      out <- c(out, ln(nm, paste(mapply(function(s, v) mc(width, v),
                                        tags_here, add_rows[[nm]][match(tags_here, tn)]),
                                 collapse = " & ")))
    for (k in stats)
      out <- c(out, ln(stat_lab[[k]], paste(vapply(tags_here, function(s) mc(width, stat_val(s, k)), ""),
                                           collapse = " & ")))
    out
  }

  if (layout == "side") {
    ncols <- nt * K
    cols  <- unlist(lapply(tn, function(s) lapply(blocks, function(b) list(s = s, b = b))),
                    recursive = FALSE)
    h1 <- spans(rep(esc(tn), each = K))
    h2 <- spans(paste(rep(tn, each = K), rep(grp, nt)), rep(grp, nt))
    head <- c(ln("", paste(h1$cells, collapse = " & ")), h1$rules,
              if (any(nzchar(grp))) c(ln("", paste(h2$cells, collapse = " & ")), h2$rules),
              ln("", paste(rep(clab, nt), collapse = " & ")))
    for (r in rows_main) add(coef_lines(r, cols))
    if (length(rows_cum)) { add("\\midrule"); for (r in rows_cum) add(coef_lines(r, cols)) }
    if (length(stats) || length(add_rows)) add(c("\\midrule", spanned_stat_lines(tn, K)))
  }

  if (layout == "stacked") {
    ncols <- K
    h2 <- spans(grp)
    head <- c(if (any(nzchar(grp))) c(ln("", paste(h2$cells, collapse = " & ")), h2$rules),
              ln("", paste(clab, collapse = " & ")))
    for (i in seq_along(tn)) {
      s <- tn[i]
      cols <- lapply(blocks, function(b) list(s = s, b = b))
      add(c(if (i > 1) "\\midrule",
            paste0(mc(K + 1, sprintf("\\textit{Panel %s: %s}", LETTERS[i], esc(s)), "l"), " \\\\"),
            "\\addlinespace[2pt]"))
      for (r in rows_main) add(coef_lines(r, cols))
      if (length(rows_cum)) { add("\\addlinespace"); for (r in rows_cum) add(coef_lines(r, cols)) }
      if (length(stats) || length(add_rows)) add(c("\\addlinespace", spanned_stat_lines(s, K)))
    }
  }

  if (layout == "long") {
    ncols <- nt
    head <- c(ln("", paste(esc(tn), collapse = " & ")),
              if (number_cols) ln("", paste(sprintf("(%d)", seq_len(nt)), collapse = " & ")))
    for (j in seq_along(blocks)) {
      b <- blocks[j]
      cols <- lapply(tn, function(s) list(s = s, b = b))
      add(c(if (j > 1) "\\addlinespace",
            paste0(mc(nt + 1, sprintf("\\textit{%s}", rlab[j]), "l"), " \\\\")))
      for (r in c(rows_main, rows_cum)) add(coef_lines(r, cols))
    }
    if (length(stats) || length(add_rows)) add(c("\\midrule", spanned_stat_lines(tn, 1)))
  }

  # -- note -----------------------------------------------------------------
  se_name <- c(dk = "Driscoll--Kraay", iid = "Conventional", clst_i = "Region-clustered",
               clst_t = "Date-clustered", clst_it = "Two-way clustered")[[se]]
  st_txt  <- paste(sprintf("$^{%s}p<%s$", strrep("*", seq_along(stars)),
                           formatC(stars, format = "fg")), collapse = ", ")
  what    <- if (type == "pw") "distributed-lag coefficients (effect on monthly inflation"
             else "cumulative effects (effect on the price level"
  unit    <- if (scale == 100) if (type == "pw") ", percentage points)" else ", percent)" else ")"
  note <- if (auto_note) paste0("Entries are ", what, unit, ". ", se_name,
                                " standard errors in parentheses. ", st_txt, ".")
  if (!is.null(notes)) note <- paste(note, notes)

  tex <- c(
    sprintf("\\begin{table}[%s]", placement),
    "\\centering",
    size,
    if (!is.null(caption)) sprintf("\\caption{%s}", caption),
    if (!is.null(label))   sprintf("\\label{%s}", label),
    "\\begin{threeparttable}",
    sprintf("\\begin{tabular}{l%s}", strrep("c", ncols)),
    "\\toprule",
    head,
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    if (length(note) && nzchar(note))
      c("\\begin{tablenotes}[flushleft]", "\\footnotesize",
        sprintf("\\item \\textit{Notes:} %s", note), "\\end{tablenotes}"),
    "\\end{threeparttable}",
    "\\end{table}"
  )
  tex <- paste(tex, collapse = "\n")
  if (!is.null(file)) {
    if (!dir.exists(dirname(file))) dir.create(dirname(file), recursive = TRUE)
    writeLines(tex, file)
  }
  invisible(tex)
}


# ============================================================================
# Leads / anticipation tests
# ============================================================================
# ----------------------------------------------------------------------------
# pretest_leads(): Wald tests on the lead coefficients of one run
#   H0 (joint) : all leads of a shock = 0          chi2(q)  and F(q, T-1)
#   H0 (sum)   : sum of the leads of a shock = 0   chi2(1)
#   attr "all_shocks": one Wald test on every lead of every shock. With a
#              Driscoll-Kraay covariance and ~24 restrictions this test
#              over-rejects badly (60% at 5% in a simulation of this panel):
#              do NOT use it as the headline test. Use p_joint / p_sum per
#              shock, with p.adjust(..., "holm") across shocks if needed.
# ----------------------------------------------------------------------------
pretest_leads <- function(tag, blocks = NULL, se = "dk", SAVE_DIR = OUT_DIR) {
  itp <- readRDS(file.path(SAVE_DIR, paste0("results_", tag, ".rds")))
  if (identical(itp$method, "lp")) stop("pretest_leads() is for DL runs estimated with leads")
  V   <- itp$SEs$V_and_SEs[[se]][[1]]
  b   <- itp$beta
  res <- itp$irfs_single
  if (is.null(blocks)) blocks <- setdiff(unique(res$block), grep("^c_", res$block, value = TRUE))
  nT  <- length(unique(itp$ids$date))

  wald <- function(idx, R = diag(length(idx))) {
    rb <- R %*% b[idx]
    W  <- as.numeric(t(rb) %*% solve(R %*% V[idx, idx, drop = FALSE] %*% t(R)) %*% rb)
    q  <- nrow(R)
    c(stat = W, df = q, p_chi2 = pchisq(W, q, lower.tail = FALSE),
      p_F = pf(W / q, q, nT - 1, lower.tail = FALSE))
  }

  rows <- lapply(blocks, function(bl) {
    idx <- which(res$block == bl & res$h < 0)
    if (!length(idx)) stop("no leads for ", bl)
    j <- wald(idx)
    s <- wald(idx, matrix(1, 1, length(idx)))
    data.frame(block = bl, n_leads = length(idx),
               W_joint = j[["stat"]], p_joint = j[["p_chi2"]], p_joint_F = j[["p_F"]],
               sum_leads = sum(b[idx]), p_sum = s[["p_chi2"]],
               min_p_single = min(itp$ci_as_SEs_pw[[se]]$p[idx]))
  })
  out <- do.call(rbind, rows)
  all_idx <- which(res$block %in% blocks & res$h < 0)
  a <- wald(all_idx)
  attr(out, "all_shocks") <- c(W = a[["stat"]], df = a[["df"]],
                               p_chi2 = a[["p_chi2"]], p_F = a[["p_F"]])
  out
}
