# Compare volatility models with EWMA98
# Section 5.2 (Table 2) and Appendix B (Tables B1 and B2)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))

idx <- PERIODS[["2001-2025"]]
UNIVARIATE <- c("EWMA94", "GJR-GARCH", "EGARCH", "Component GARCH")
MULTIVARIATE <- c("BEKK", "DCC-GARCH", "GO-GARCH")
MODELS <- c("EWMA98", UNIVARIATE, MULTIVARIATE)

# (Table 2, Panel A) Adjust the seven comparisons with EWMA98 using Holm's method
# Find the 90% confidence set for all eight models
r <- model_rows(MODELS, idx)
cells_a <- function(m) { x <- r[model == m]; c(paste0(fmt(x$rtl, 4), star(x$p_holm)), tick(x$mcs), counts(x$uc, x$cc, x$dq), x$pass, fmt(x$cross, 2)) }
body_a <- c(row("EWMA98", cells_a("EWMA98")), group(6, "Univariate models"), sapply(UNIVARIATE, function(m) indent(m, cells_a(m))),
  group(6, "Multivariate models"), sapply(MULTIVARIATE, function(m) indent(m, cells_a(m))))

# (Table 2, Panel B) Adjust the seven p-values separately for each maturity using Holm's method
by_mat <- rbindlist(lapply(MODELS[-1], function(m) data.table(model = m, maturity = seq_along(MATURITIES),
  rtl = rtl_by_maturity(LOSS[[m]], LOSS$EWMA98, idx), p = sapply(seq_along(MATURITIES), function(j) dm_p(LOSS[[m]][idx, j], LOSS$EWMA98[idx, j])))))
by_mat[, p_holm := holm(p), by = maturity]

cells_b <- function(m) { x <- by_mat[model == m][order(maturity)]; paste0(fmt(x$rtl, 4), star(x$p_holm)) }
body_b <- c(row("EWMA98", rep("1.0000", length(MATURITIES))), group(6, "Univariate models"), sapply(UNIVARIATE, function(m) indent(m, cells_b(m))),
  group(6, "Multivariate models"), sapply(MULTIVARIATE, function(m) indent(m, cells_b(m))))

write_table("tab_vol_model_screen.tex", "Accuracy, calibration and ordering of the volatility models", "tab:vol-model-screen",
  list(tabular("l r c r r r", row("Model", "rTL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)"), body_a, panel_head(6, "Panel A: all maturities")),
    tabular("l rrrrr", row("Model", MATURITIES), body_b, panel_head(6, "Panel B: by maturity"))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL is tick loss over the 23 quantiles relative to EWMA98, averaged over maturities in Panel A. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles. $^{*}$ marks a Diebold--Mariano $p<0.05$ against EWMA98, Holm-adjusted over the models in the table, and \\checkmark{} the 90\\% model confidence set. Standard GARCH is omitted because its regressors equal those of DCC-GARCH.")

# ---- Tables B1 and B2: hit rates
hit_cell <- function(rate, p_uc, p_cc) paste0(ifelse(rejects(p_uc), paste0("\\textbf{", fmt(rate, 1), "}"), fmt(rate, 1)), ifelse(rejects(p_cc), "$^{\\dagger}$", ""))

hit_table <- function(levels, file, caption, label, note) {
  body <- c()
  for (m in c("EWMA98", "EWMA94", "BEKK", "GO-GARCH")) {
    if (length(body)) body <- c(body, "\\midrule")
    body <- c(body, group(length(levels) + 1, m)); cells <- tail_cells(LOG$q[[m]], Y, idx, levels)
    for (j in seq_along(MATURITIES)) { x <- cells[maturity == j]; body <- c(body, indent(MATURITIES[j], hit_cell(x$hit_rate, x$uc, x$cc))) }
  }

  header <- c(sprintf(" & \\multicolumn{%d}{c}{Quantile (\\%%)} \\\\", length(levels)), sprintf("\\cmidrule(lr){2-%d}", length(levels) + 1),
    row("Maturity", formatC(100 * TAUS[levels], format = "fg")))
  write_table(file, caption, label, list(tabular(paste0("l ", strrep("r ", length(levels))), header, body)), note)
}

hit_table(which(TAUS <= 0.50 + 1e-9), "P1_volmodels-std-hits-lockstep-w4000-2025-aligned-lower.tex", "Volatility model hit rates at quantiles 1--50\\%",
  "table:p1-volmodels-std-hits-lockstep-w4000-2025-aligned-lower",
  "Forecasts cover 2001--2025 (6,023 dates). Hit rates are the percentage of dates on which the log-yield change falls below the forecast quantile. Bold marks an unconditional and $^{\\dagger}$ a conditional coverage rejection at 5\\%.")
hit_table(which(TAUS >= 0.55 - 1e-9), "P1_volmodels-std-hits-lockstep-w4000-2025-aligned-upper.tex", "Volatility model hit rates at quantiles 55--99\\%",
  "table:p1-volmodels-std-hits-lockstep-w4000-2025-aligned-upper", "Hit rates and marks as in Table~\\ref{table:p1-volmodels-std-hits-lockstep-w4000-2025-aligned-lower}.")
cat("Section 5.2: Table 2, B1, B2 written\n")
