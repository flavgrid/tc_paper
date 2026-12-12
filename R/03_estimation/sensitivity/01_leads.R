# ============================================================================
# 01_leads.R : item 1, leads (no anticipation)
# ----------------------------------------------------------------------------
#   lead coefficients and joint Wald tests, headline and food
# Needs sens_data.RDS from 00_data_baseline.R. Run from the repository root.
# ============================================================================

rm(list = ls())
source("config.R")
source(file.path(CODE_DIR, "03_estimation/libraries.R"))
source(file.path(CODE_DIR, "03_estimation/sensitivity/fn-&-sens.R"))
library(ggplot2)

OUT_DIR <- file.path(OUT_EST, "sensitivity", "leads")
list2env(readRDS(file.path(OUT_DIR, "sens_data.RDS")), envir = globalenv())

# ============================================================================
# 3. ITEM 1: LEADS
# ============================================================================

# -- baseline on the leads sample (leads lose the last FL months) --------------
est_base_sb_y1 <- feols(fml_base_y1, data = data, panel.id = ~ region_id + date_id,
                        subset = !is.na(data$w1_f3), vcov = "DK")
est_base_sb_y2 <- feols(fml_base_y2, data = data, panel.id = ~ region_id + date_id,
                        subset = !is.na(data$w1_f3), vcov = "DK")

etable(est_base_y2, est_base_sb_y2, keep = "w4_|r4_")
nobs(est_base_y2); nobs(est_base_sb_y2)
sapply(c("w3", "w4", "r3", "r4"), function(s)
  100 * c(full = sum(coef(est_base_y2)[paste0(s, "_l", 0:2)]),
          sub  = sum(coef(est_base_sb_y2)[paste0(s, "_l", 0:2)])))

# -- regression with leads -----------------------------------------------------
fml_lead_y1 <- as.formula(paste("y1 ~", paste(c(X, C, LD), collapse = " + "), "|", FE))
fml_lead_y2 <- as.formula(paste("y2 ~", paste(c(X, C, LD), collapse = " + "), "|", FE))
est_lead_y1 <- feols(fml_lead_y1, data = data, panel.id = ~ region_id + date_id, vcov = "DK")
est_lead_y2 <- feols(fml_lead_y2, data = data, panel.id = ~ region_id + date_id, vcov = "DK")

saveRDS(list(y1 = est_lead_y1, y2 = est_lead_y2), file.path(OUT_DIR, "est_leads.RDS"))

# -- lead coefficients and joint test per shock --------------------------------
coeftable(est_lead_y2)[LD, ]
for (s in shocks) {
  cat(s, ": ")
  print(wald(est_lead_y2, keep = paste0("^", s, "_f"), print = FALSE)$p)
}
coeftable(est_lead_y1)[LD, ]
for (s in shocks) {
  cat(s, ": ")
  print(wald(est_lead_y1, keep = paste0("^", s, "_f"), print = FALSE)$p)
}

# -- joint tests in a table ----------------------------------------------------
lead_tests <- do.call(rbind, lapply(c(y1 = "Headline", y2 = "Food"), function(o) {
  est <- if (o == "Headline") est_lead_y1 else est_lead_y2
  p   <- c(sapply(shocks, function(s) wald(est, keep = paste0("^", s, "_f"), print = FALSE)$p),
           all = wald(est, keep = "_f", print = FALSE)$p)
  data.frame(outcome = o, shock = names(p), wald_p = unname(p))
}))
# write.csv(lead_tests, file.path(OUT_DIR, "lead_tests.csv"), row.names = FALSE)
