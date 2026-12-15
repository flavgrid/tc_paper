# ============================================================================
# DL_cpi_psa.R : regional CPI from PSA OpenStat (PXWeb API) -> est_inputs/
# ----------------------------------------------------------------------------
# Reads   CPI (config_data.R)
# Writes  data/raw/cpi_psa/*.csv              raw API pulls (cached, long format)
#         data/generated/cpi/old17/           cpi_main.csv, cpi_food.csv,
#         data/generated/cpi/new18/             weights_hdl.csv, weights_food.csv,
#                                               checks.csv
#         est_inputs/cpi_main.csv, cpi_food.csv, weights_*.csv
#                                             (geography CPI$geography, if
#                                              CPI$write_est_inputs)
#
# Same layout as the files the paper used (all_cpi_panel.csv and
# food_decomp_panel.csv): one row per region x month, columns cat_0, cat_1,
# cat_1_1, cat_2 ... cat_13 and cat_food_1 ... cat_food_9, 2018 = 100.
#
# Idempotent: a table is pulled again only when PSA's "updated" stamp changed.
# Set FORCE_CPI <- TRUE to pull everything again.
# ============================================================================

if (!exists("ROOT")) source("config.R")
source(file.path(CODE_DIR, "00_data", "fn-&-data.R"))

FORCE_CPI <- get0("FORCE_CPI", ifnotfound = FALSE)
CPI_RAW   <- file.path(DIR_RAW, "cpi_psa")
CPI_GEN   <- file.path(DIR_GEN, "cpi")
dir.create(CPI_RAW, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------------------------
# What we keep
# ----------------------------------------------------------------------------
# COICOP codes as PSA writes them -> column names used by the estimation code
MAIN <- data.table(code = c("0", "01", "01.1", sprintf("%02d", 2:13)),
                   name = c("cat_0", "cat_1", "cat_1_1", paste0("cat_", 2:13)))
FOOD <- data.table(code = sprintf("01.1.%d", 1:9), name = sprintf("cat_food_%d", 1:9))
COMS <- rbind(MAIN, FOOD)

# region names used everywhere else (shapefile, wind/rain panels) and the
# pattern that finds each one in PSA's labels (upper case, regions only)
REGIONS <- data.table(
  region  = c("NCR", "CAR", "Ilocos Region", "Cagayan Valley", "Central Luzon",
              "Calabarzon", "Mimaropa", "Bicol Region", "Western Visayas",
              "Central Visayas", "Eastern Visayas", "Zamboanga Peninsula",
              "Northern Mindanao", "Davao Region", "Soccsksargen", "Caraga",
              "ARMM", "NIR"),
  pattern = c("NATIONAL CAPITAL", "CORDILLERA", "ILOCOS", "CAGAYAN VALLEY",
              "CENTRAL LUZON", "CALABARZON", "MIMAROPA", "BICOL", "WESTERN VISAYAS",
              "CENTRAL VISAYAS", "EASTERN VISAYAS", "ZAMBOANGA", "NORTHERN MINDANAO",
              "DAVAO", "SOCCSKSARGEN", "CARAGA", "MUSLIM MINDANAO", "NEGROS ISLAND"))

# Negros Island Region, put back where it was before (old geographic code)
NEGROS_BACK <- list("Western Visayas" = c("NEGROS OCCIDENTAL", "CITY OF BACOLOD"),
                    "Central Visayas" = c("NEGROS ORIENTAL", "SIQUIJOR"))

# ============================================================================
# PXWeb helpers
# ============================================================================
px_url <- function(folder, id = NULL) paste(c(CPI$api, folder, id), collapse = "/")

#' Find a table in a folder by title (regex), falling back to its id.
px_find <- function(folder, spec, fallback_id) {
  lst <- fromJSON(http_get(px_url(folder)))
  hit <- lst[grepl(spec$title, lst$text), ]
  if (nrow(hit) == 0) hit <- lst[lst$id == fallback_id, ]
  if (nrow(hit) != 1) stop("Cannot identify the table '", spec$title, "' in ", folder,
                           ". Check CPI$tables in config_data.R against ", px_url(folder))
  list(folder = folder, id = hit$id, title = hit$text, updated = hit$updated %||% "")
}

#' Metadata: one data.table per variable (code, text) and the variable list.
px_meta <- function(tab) {
  m <- fromJSON(http_get(px_url(tab$folder, tab$id)), simplifyVector = FALSE)
  vars <- lapply(m$variables, function(v)
    data.table(code = unlist(v$values), text = unlist(v$valueTexts)))
  names(vars) <- vapply(m$variables, `[[`, "", "code")
  attr(vars, "time") <- vapply(m$variables, function(v) isTRUE(v$time), TRUE)
  vars
}

com_code <- function(txt) {
  x <- trimws(sub(" - .*$", "", txt))
  x[grepl("^0+$", x) | grepl("ALL ITEMS", toupper(txt))] <- "0"
  x
}

#' Geolocation table with region / province structure.
#' depth 0 = PHILIPPINES, 1 = region (".."), 2 = province or city ("....").
px_geo <- function(geo) {
  g <- copy(geo)
  g[, depth := nchar(sub("^(\\.*).*$", "\\1", text)) / 2]
  g[, name := toupper(trimws(sub("^\\.+", "", text)))]
  g[, parent := {
    p <- character(.N); cur <- NA_character_
    for (i in seq_len(.N)) { if (depth[i] == 1) cur <- name[i]; p[i] <- if (depth[i] == 2) cur else NA }
    p
  }]
  # region names of the paper
  g[, region := NA_character_]
  for (k in seq_len(nrow(REGIONS)))
    g[depth == 1 & !startsWith(name, "AREAS OUTSIDE") &
        grepl(REGIONS$pattern[k], name, fixed = TRUE), region := REGIONS$region[k]]
  g[depth == 0, region := "PHL"]
  g
}

#' Pull a table for the given geolocation and commodity codes. Long format:
#' geo (upper-case name), com (COICOP code), year, month (NA when no time), value.
px_fetch <- function(tab, meta, geo_codes, com_codes, first_year = NULL) {
  time_vars <- names(meta)[attr(meta, "time")]
  other     <- setdiff(names(meta), c("Geolocation", "Commodity Description"))
  sel <- list(Geolocation = geo_codes, `Commodity Description` = com_codes)
  for (v in other) {
    vals <- meta[[v]]
    if (v == "Year" && !is.null(first_year)) vals <- vals[as.integer(text) >= first_year]
    if (v == "Period") vals <- vals[text %in% month.abb]            # drops "Ave"
    if (v %in% time_vars && v != "Year" && !is.null(first_year)) {  # single time variable
      yr <- as.integer(sub("^.*?(\\d{4}).*$", "\\1", vals$text))
      vals <- vals[is.na(yr) | yr >= first_year]
    }
    sel[[v]] <- vals$code
  }
  n_other <- prod(lengths(sel[other]))
  # chunk commodities, then geographies, under the cell limit
  per_com  <- max(1, floor(CPI$cell_limit / (n_other * length(geo_codes))))
  com_chunks <- split(com_codes, ceiling(seq_along(com_codes) / per_com))
  per_geo  <- max(1, floor(CPI$cell_limit / n_other))
  geo_chunks <- split(geo_codes, ceiling(seq_along(geo_codes) / per_geo))

  out <- list()
  for (cc in com_chunks) for (gc in geo_chunks) {
    s <- sel; s$Geolocation <- gc; s$`Commodity Description` <- cc
    body <- list(query = lapply(names(s), function(v)
      list(code = v, selection = list(filter = "item", values = as.list(s[[v]])))),
      response = list(format = "json"))
    res <- fromJSON(http_post_json(px_url(tab$folder, tab$id), body), simplifyVector = FALSE)
    cols <- vapply(res$columns, `[[`, "", "code")
    typ  <- vapply(res$columns, `[[`, "", "type")
    keyc <- cols[typ != "c"]
    if (!length(res$data)) next
    k <- do.call(rbind, lapply(res$data, function(d) unlist(d$key)))
    v <- vapply(res$data, function(d) as.character(d$values[[1]] %||% NA), "")
    dt <- as.data.table(k); setnames(dt, keyc)
    dt[, value := suppressWarnings(as.numeric(v))]          # ".." -> NA
    out[[length(out) + 1]] <- dt
    Sys.sleep(1)                                           # be gentle with the API
  }
  dt <- rbindlist(out)
  # codes -> texts
  for (v in names(meta)) if (v %in% names(dt))
    dt[, (v) := meta[[v]]$text[match(get(v), meta[[v]]$code)]]
  dt[, geo := toupper(trimws(sub("^\\.+", "", Geolocation)))]
  dt[, com := com_code(`Commodity Description`)]
  # time
  if (all(c("Year", "Period") %in% names(dt))) {
    dt[, `:=`(year = as.integer(Year), month = match(Period, month.abb))]
  } else if (length(time_vars) == 1 && time_vars %in% names(dt)) {
    tt <- dt[[time_vars]]
    dt[, year := as.integer(sub("^.*?(\\d{4}).*$", "\\1", tt))]
    mm <- suppressWarnings(as.integer(sub("^.*M(\\d{2}).*$", "\\1", tt)))
    mm[is.na(mm)] <- match(substr(sub("^.*?([A-Za-z]{3})[A-Za-z]*.*$", "\\1", tt[is.na(mm)]), 1, 3), month.abb)
    dt[, month := mm]
  } else {
    dt[, `:=`(year = NA_integer_, month = NA_integer_)]
  }
  dt[, .(geo, com, year, month, value)]
}

#' Cached pull: re-downloads only when PSA's "updated" stamp or the request changed.
px_cached <- function(role, geography, folder, geo_want, first_year = NULL) {
  spec <- CPI$tables[[role]]
  tab  <- px_find(folder, spec, if (geography == "old") spec$id_old else spec$id_new)
  f    <- file.path(CPI_RAW, sprintf("%s_%s.csv", geography, role))
  stamp_f <- sub("\\.csv$", ".json", f)
  meta <- px_meta(tab)
  geo  <- px_geo(meta$Geolocation)
  coms <- meta$`Commodity Description`[com_code(text) %in% COMS$code]
  miss <- setdiff(COMS$code, com_code(coms$text))
  if (length(miss)) warning(tab$id, ": commodities not found: ", paste(miss, collapse = ", "), call. = FALSE)
  gsel <- geo[geo_want(geo)]
  stamp <- list(id = tab$id, updated = tab$updated, geo = sort(gsel$code),
                com = sort(coms$code), first_year = first_year)
  stamp_txt <- as.character(toJSON(stamp, auto_unbox = TRUE))
  if (!FORCE_CPI && file.exists(f) && file.exists(stamp_f) &&
      identical(paste(readLines(stamp_f, warn = FALSE), collapse = ""), stamp_txt)) {
    msg("%-8s %-7s up to date (%s, updated %s)", geography, role, tab$id, tab$updated)
  } else {
    msg("%-8s %-7s pulling %s: %s", geography, role, tab$id, tab$title)
    dt <- px_fetch(tab, meta, gsel$code, coms$code, first_year)
    fwrite(dt, f)
    writeLines(stamp_txt, stamp_f)
    log_manifest("cpi_psa", f, px_url(tab$folder, tab$id), note = paste("updated", tab$updated))
  }
  list(data = fread(f, colClasses = list(character = c("geo", "com"))), geo = geo, tab = tab)
}

# ============================================================================
# 1. Pull
# ============================================================================
is_region   <- function(g) g$depth <= 1 & !is.na(g$region)
is_reg_prov <- function(g) is_region(g) |
  (g$depth == 2 & g$parent %in% g[region %in% c("Western Visayas", "Central Visayas", "NIR"), name])

old_back <- px_cached("back",    "old", CPI$folder_old, is_region, CPI$first_year)
old_cur  <- px_cached("current", "old", CPI$folder_old, is_region)
old_w    <- px_cached("weights", "old", CPI$folder_old, is_region)
new_back <- px_cached("back",    "new", CPI$folder_new, is_region, CPI$first_year)
new_cur  <- px_cached("current", "new", CPI$folder_new, is_reg_prov)
new_w    <- px_cached("weights", "new", CPI$folder_new, is_reg_prov)

#' attach the paper's region name to a pull (provinces keep NA)
with_region <- function(p) {
  d <- merge(p$data, unique(p$geo[, .(geo = name, region, depth, parent)]), by = "geo", all.x = TRUE)
  d[!is.na(year) & !is.na(month), date := as.Date(sprintf("%d-%02d-01", year, month))]
  d
}
ob <- with_region(old_back); oc <- with_region(old_cur);  ow <- with_region(old_w)
nb <- with_region(new_back); nc <- with_region(new_cur);  nw <- with_region(new_w)

stopifnot(setequal(unique(oc[depth == 1, region]), REGIONS$region[1:17]),
          setequal(unique(nc[depth == 1, region]), REGIONS$region))

# ============================================================================
# 2. Old geography (17 regions), extended past PSA's last old-geography month
# ============================================================================
# A regional index is the weight-averaged index of its provinces (fixed 2018
# weights, all indices 2018 = 100). Rebuild Western and Central Visayas in
# their old borders from the new provincial indices.
wprov <- unique(nw[depth == 2 & !is.na(value), .(geo, com, w = value)], by = c("geo", "com"))
reaggregate <- function(region_new, extra) {
  members <- c(nc[depth == 2 & parent == nc[depth == 1 & region == region_new, geo[1]], unique(geo)],
               extra)
  d <- merge(nc[depth == 2 & geo %in% members, .(geo, com, date, value)], wprov, by = c("geo", "com"))
  stopifnot(setequal(unique(d$geo), members))
  d[!is.na(value), .(value = sum(w * value) / sum(w)), by = .(com, date)]
}
recon <- rbind(
  nc[depth == 1 & !region %in% c("Western Visayas", "Central Visayas", "NIR"),
     .(region, com, date, value)],
  reaggregate("Western Visayas", NEGROS_BACK[["Western Visayas"]])[, region := "Western Visayas"],
  reaggregate("Central Visayas", NEGROS_BACK[["Central Visayas"]])[, region := "Central Visayas"])

# checks: (a) the method itself, on the new geography; (b) the rebuilt old
# regions against the published old-geography index, over 2018 to its end.
method_chk <- merge(
  reaggregate("Western Visayas", character(0))[, region := "Western Visayas"],
  nc[depth == 1 & region == "Western Visayas", .(region, com, date, pub = value)],
  by = c("region", "com", "date"))
overlap <- merge(recon, oc[depth == 1, .(region, com, date, pub = value)],
                 by = c("region", "com", "date"))
setorder(overlap, region, com, date)
overlap[, `:=`(dlog_rec = c(NA, diff(log(value))), dlog_pub = c(NA, diff(log(pub)))), by = .(region, com)]
checks <- rbind(
  data.table(check = "method: Western Visayas (new) rebuilt from its provinces",
             max_abs_diff = method_chk[, max(abs(value - pub), na.rm = TRUE)]),
  overlap[, .(check = paste("old geography rebuilt vs published:", region),
              max_abs_diff = max(abs(value - pub), na.rm = TRUE),
              max_abs_diff_dlog_pct = 100 * max(abs(dlog_rec - dlog_pub), na.rm = TRUE)),
          by = region][, region := NULL],
  fill = TRUE)
print(checks, digits = 3)
if (any(checks$max_abs_diff > CPI$max_overlap_diff, na.rm = TRUE))
  warning("The rebuilt old-geography index misses the published one by more than ",
          CPI$max_overlap_diff, " points somewhere: see data/generated/cpi/old17/checks.csv",
          call. = FALSE)

# chain-link at the last month of the old-geography table
last_old <- oc[depth == 1 & !is.na(value), max(date)]
link <- merge(recon[date >= last_old],
              recon[date == last_old, .(region, com, base_rec = value)], by = c("region", "com"))
link <- merge(link, oc[depth == 1 & date == last_old, .(region, com, base_pub = value)],
              by = c("region", "com"))
ext  <- link[date > last_old, .(region, com, date, value = base_pub * value / base_rec)]

old17 <- rbind(ob[depth == 1 & date < as.Date("2018-01-01"), .(region, com, date, value)],
               oc[depth == 1, .(region, com, date, value)],
               ext)
msg("old17: PSA old geography to %s, extended to %s", format(last_old, "%Y-%m"),
    format(max(old17[!is.na(value), date]), "%Y-%m"))

# ============================================================================
# 3. New geography (18 regions)
# ============================================================================
new18 <- rbind(nb[depth == 1 & date < as.Date("2018-01-01"), .(region, com, date, value)],
               nc[depth == 1, .(region, com, date, value)])

# ============================================================================
# 4. Write
# ============================================================================
write_set <- function(panel, w, geography, chk = NULL) {
  dir <- file.path(CPI_GEN, geography); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  panel <- panel[date >= as.Date(sprintf("%d-01-01", CPI$first_year))]
  stopifnot(!anyDuplicated(panel[, .(region, com, date)]))
  # keep months every region has (PSA can publish a month for some series first)
  last_full <- panel[com == "0", .(n = sum(!is.na(value))), by = date][n == uniqueN(panel$region), max(date)]
  panel <- panel[date <= last_full]

  wide <- function(map) {
    d <- dcast(panel[com %in% map$code], region + date ~ com, value.var = "value")
    setnames(d, map$code, map$name, skip_absent = TRUE)
    for (nm in setdiff(map$name, names(d))) d[, (nm) := NA_real_]
    setorder(d, region, date)
    d[, date := format(date, "%Y-%m-%d")]
    d[, c(map$name, "date", "region"), with = FALSE]
  }
  fwrite(wide(MAIN), file.path(dir, "cpi_main.csv"))
  fwrite(wide(FOOD), file.path(dir, "cpi_food.csv"))

  # weights: same layout as est_inputs/weights_*.csv (PHL first)
  ww <- w[depth <= 1 & !is.na(region), .(region, com, value)]
  wwide <- function(map) {
    d <- dcast(ww[com %in% map$code], region ~ com, value.var = "value", fun.aggregate = function(x) x[1])
    setnames(d, map$code, map$name, skip_absent = TRUE)
    d[, ord := match(region, c("PHL", REGIONS$region))]; setorder(d, ord); d[, ord := NULL]
    d[, c("region", map$name), with = FALSE]
  }
  fwrite(wwide(MAIN[name != "cat_1_1"]), file.path(dir, "weights_hdl.csv"))
  fwrite(wwide(data.table(code = c("01.1", FOOD$code), name = c("cat_food_0", FOOD$name))),
         file.path(dir, "weights_food.csv"))
  if (!is.null(chk)) fwrite(chk, file.path(dir, "checks.csv"))
  msg("%s: %d regions, %s to %s -> %s", geography, uniqueN(panel$region),
      format(min(panel$date), "%Y-%m"), format(last_full, "%Y-%m"), dir)
  invisible(last_full)
}

end17 <- write_set(old17, ow, "old17", checks)
end18 <- write_set(new18, nw, "new18")

# old17 weights: the old-geography table gives them for the 17 regions directly;
# compare with the file the paper used
if (file.exists(file.path(EST_IN, "weights_hdl.csv"))) {
  a <- fread(file.path(EST_IN, "weights_hdl.csv"))
  b <- fread(file.path(CPI_GEN, "old17", "weights_hdl.csv"))
  cm <- intersect(setdiff(names(a), "region"), names(b))
  d <- merge(melt(a, id.vars = "region", measure.vars = cm), melt(b, id.vars = "region", measure.vars = cm),
             by = c("region", "variable"))
  msg("weights_hdl: max |PSA now - est_inputs| = %.4f", d[, max(abs(value.x - value.y), na.rm = TRUE)])
}

# ============================================================================
# 5. Revisions against the current est_inputs/, then install
# ============================================================================
CPI_STATUS <- data.table(source = "PSA CPI",
                         version = paste(old_cur$tab$id, old_cur$tab$updated, "/", new_cur$tab$id, new_cur$tab$updated),
                         last_month = format(if (CPI$geography == "old17") end17 else end18, "%Y-%m"),
                         note = paste("geography", CPI$geography))

src <- file.path(CPI_GEN, CPI$geography)
for (f in c("cpi_main.csv", "cpi_food.csv")) {
  if (file.exists(file.path(EST_IN, f))) {
    a <- melt(fread(file.path(EST_IN, f)), id.vars = c("date", "region"))
    b <- melt(fread(file.path(src, f)), id.vars = c("date", "region"))
    d <- merge(a, b, by = c("date", "region", "variable"))
    msg("%s: %d values in common with est_inputs, max |revision| = %.3f index points",
        f, nrow(d), d[, max(abs(value.x - value.y), na.rm = TRUE)])
  }
}
if (CPI$write_est_inputs) {
  for (f in c("cpi_main.csv", "cpi_food.csv", "weights_hdl.csv", "weights_food.csv"))
    file.copy(file.path(src, f), file.path(EST_IN, f), overwrite = TRUE)
  msg("Installed %s CPI files in est_inputs/", CPI$geography)
}
