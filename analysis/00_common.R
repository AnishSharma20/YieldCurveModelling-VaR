# Load the data and functions shared by the analysis scripts

source(file.path(Sys.getenv("VAR_ROOT", "."), "R", "settings.R"))
source(file.path(ROOT, "R", "evaluation.R"))
source(file.path(ROOT, "R", "tables.R"))

Y <- LOG$actual                                   # realised log-yield changes [day, maturity]
LOSS <- lapply(LOG$q, daily_loss, y = Y)          # tick loss over the 23 levels [day, maturity]

# Compare one model's loss with the benchmark and run the DM test
# Count coverage rejections and measure how often quantiles cross
model_row <- function(m, idx, ref = "EWMA98", q = LOG$q, loss = LOSS, y = Y) {
  cs <- coverage_summary(tail_cells(q[[m]], y, idx))

  list(model = m, rtl = rtl_overall(loss[[m]], loss[[ref]], idx),
    p = if (m == ref) NA_real_ else dm_p_overall(loss[[m]], loss[[ref]], idx),
    uc = cs$uc, cc = cs$cc, dq = cs$dq, pass = cs$pass, cross = crossing_pct(q[[m]], idx))
}

# Use Holm's method to adjust the p-values for comparisons with the benchmark
# Mark the models in the 90% confidence set
model_rows <- function(models, idx, ref = "EWMA98", mcs_set = models, q = LOG$q, loss = LOSS, y = Y) {
  r <- rbindlist(lapply(models, function(m) model_row(m, idx, ref, q, loss, y)))

  r[model != ref, p_holm := holm(p)]
  mcs <- in_mcs(loss[mcs_set], idx)
  r[, mcs := model %in% names(mcs)[mcs]]
  r[]
}

# Format each model's results as one table row
standard_cells <- function(r) c(paste0(fmt(r$rtl, 4), star(r$p_holm)), tick(r$mcs), counts(r$uc, r$cc, r$dq), r$pass, fmt(r$cross, 2))
