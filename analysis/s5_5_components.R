# Compare EWMA98 forecasts with three and six components
# Section 5.5 (Table 7) and Appendix E (Table E1)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
full <- PERIODS[["2001-2025"]]

# (Table 7, Panel A) Run the DM test and check which models belong to the 90% confidence set
r <- model_rows(c("EWMA98", "EWMA98-6"), full)
body_a <- sapply(c("EWMA98", "EWMA98-6"), function(m) row(if (m == "EWMA98") "EWMA98-3" else m, standard_cells(r[model == m])))

# (Table 7, Panel B) Use Holm's method for the six tail tests at each maturity
# Keep the original p-value for the test that combines all six levels
body_b <- c()

for (j in seq_along(MATURITIES)) {
  per_level <- sapply(TAILS, function(ti) {
    a <- tick_loss(Y[full, j], LOG$q[["EWMA98-6"]][full, ti, j], TAUS[ti]); b <- tick_loss(Y[full, j], LOG$q$EWMA98[full, ti, j], TAUS[ti])
    c(rtl = sum(a) / sum(b), p = dm_p(a, b)) })
  A <- daily_loss(LOG$q[["EWMA98-6"]], Y, TAILS)[full, j]; B <- daily_loss(LOG$q$EWMA98, Y, TAILS)[full, j]
  body_b <- c(body_b, row(MATURITIES[j], paste0(fmt(per_level["rtl", ], 4), star(holm(per_level["p", ]))), paste0(fmt(sum(A) / sum(B), 4), star(dm_p(A, B)))))
}

write_table("tab_pca.tex", "EWMA98 with three and six principal components", "tab:pca_tick_loss",
  list(tabular("l r c r r r", row("Model", "rTL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)"), body_a, panel_head(6, "Panel A: all maturities")),
    tabular("l rrr rrr r", c("    & \\multicolumn{3}{c}{Lower tail} & \\multicolumn{3}{c}{Upper tail} & \\\\", "    \\cmidrule(lr){2-4}\\cmidrule(lr){5-7}", row("Maturity", "1\\%", "2.5\\%", "5\\%", "95\\%", "97.5\\%", "99\\%", "Pooled")), body_b,
      panel_head(8, "Panel B: EWMA98-6 against EWMA98 by tail quantile"))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL is tick loss over the 23 quantiles relative to EWMA98, averaged over maturities in Panel A. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles. $^{*}$ marks a Diebold--Mariano $p<0.05$, in Panel B Holm-adjusted over the six tail quantiles except Pooled, and \\checkmark{} the 90\\% model confidence set.")

# ---- Table E1: coverage and crossing among the six tail quantiles
# (Table E1) Check whether any of the six tail quantiles cross on each day at each maturity
# Use all five maturities to calculate the overall crossing rate
tail_cross <- function(m, mats) { q <- LOG$q[[m]][full, TAILS, mats, drop = FALSE]
  100 * mean(apply(q, c(1, 3), function(v) any(diff(v) < 0))) }
uc_cc <- function(m, mats) { x <- tail_cells(LOG$q[[m]], Y, full)[maturity %in% mats]; paste0(sum(rejects(x$uc)), "/", sum(rejects(x$cc))) }

body <- c(sapply(seq_along(MATURITIES), function(j) row(MATURITIES[j], uc_cc("EWMA98", j), fmt(tail_cross("EWMA98", j), 2), uc_cc("EWMA98-6", j), fmt(tail_cross("EWMA98-6", j), 2))),
  "    \\midrule", row("All maturities", uc_cc("EWMA98", 1:5), fmt(tail_cross("EWMA98", 1:5), 2), uc_cc("EWMA98-6", 1:5), fmt(tail_cross("EWMA98-6", 1:5), 2)))
write_table("tab_app_pca_coverage.tex", "Coverage and crossing by maturity for EWMA98 and EWMA98-6", "tab:pca_coverage",
  list(tabular("l rr rr", c("    & \\multicolumn{2}{c}{EWMA98} & \\multicolumn{2}{c}{EWMA98-6} \\\\", "    \\cmidrule(lr){2-3}\\cmidrule(l){4-5}", row("Maturity", "UC/CC", "Cross (\\%)", "UC/CC", "Cross (\\%)")), body)),
  "Forecasts cover 2001--2025 (6,023 dates). UC/CC count unconditional and conditional coverage rejections at 5\\% among the six tail quantiles at each maturity. Cross is the share of dates on which two adjacent tail-quantile forecasts are strictly reversed, and All maturities pools the 30,115 maturity--date curves. This differs from the 23-quantile crossing rate in Table~\\ref{tab:pca_tick_loss}.")
cat("Section 5.5: Table 7 and E1 written\n")
