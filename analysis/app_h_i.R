# Compare coverage tests and forecasts based on log changes or basis-point changes
# Appendix H (Table H1) and Appendix I (Tables I1 and I2)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
source(file.path(ROOT, "R", "portfolio.R"))

# ---- Table H1
# (Table H1) Count rejections across 30 maturity and quantile pairs or three portfolio VaR levels
# Count a result as DQ only when DQ rejects and CC does not
dq_counts <- function(cells) c(sum(rejects(cells$uc)), sum(rejects(cells$cc)), sum(rejects(cells$dq)), sum(rejects(cells$dq) & !rejects(cells$cc)))

MATURITY_MODELS <- c("EWMA98", "EWMA94", "GJR-GARCH", "EGARCH", "Component GARCH", "BEKK", "DCC-GARCH", "GO-GARCH", "EWMA98-C", "EWMA94-C", "EWMA98-6", "COMB-ALL")
body <- group(5, "Maturities, 30 tail cells")
for (m in MATURITY_MODELS) {
  x <- lapply(PERIODS, function(idx) dq_counts(tail_cells(LOG$q[[m]], Y, idx)))
  body <- c(body, indent(m, counts(x[[1]][1:3]), x[[1]][4], counts(x[[2]][1:3]), x[[2]][4]))
}

FORECASTS <- portfolio_forecasts()
PORTFOLIO_ROWS <- c(`Bottom-up, EWMA98` = "Bottom-up log EWMA98", `Bottom-up, COMB-ALL` = "Bottom-up log COMB-ALL",
  `Direct, EWMA98` = "Direct diff EWMA98", `Direct, COMB-ALL` = "Direct diff COMB-ALL", `HS, $h=250$` = "HS h=250", `HS, $h=4{,}000$` = "HS h=4000")
body <- c(body, group(5, "Portfolio, three VaR levels"))

for (lab in names(PORTFOLIO_ROWS)) {
  v <- FORECASTS[[PORTFOLIO_ROWS[[lab]]]]
  x <- lapply(PERIODS, function(idx) { cells <- rbindlist(lapply(seq_along(PORT$alphas), function(i) { a <- PORT$alphas[i]; h <- as.integer(PORT$return[idx] < v[idx, i])
    data.table(uc = kupiec_p(h, a), cc = cc_p_continuity(h, a), dq = dq_p(PORT$return[idx], v[idx, i], a)) })); dq_counts(cells) })
  body <- c(body, indent(lab, counts(x[[1]][1:3]), x[[1]][4], counts(x[[2]][1:3]), x[[2]][4]))
}

write_table("tab_app_dq.tex", "Coverage rejections with the dynamic quantile test", "tab:app-dq",
  list(tabular("l rr rr", c("    & \\multicolumn{2}{c}{2001--2025} & \\multicolumn{2}{c}{2001--2019} \\\\", "    \\cmidrule(lr){2-3}\\cmidrule(l){4-5}",
    row("Model", "UC/CC/DQ", "DQ only", "UC/CC/DQ", "DQ only")), body)),
  "UC/CC/DQ count unadjusted unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\%, among the 30 tail cells for maturities and the three VaR levels for the portfolio. DQ only counts DQ rejections without a CC rejection. The bottom-up route uses log-yield changes and the direct route factors built on basis-point changes. Standard GARCH is omitted because its regressors equal those of DCC-GARCH.")

# ---- Table I1: log-yield and basis-point changes
# (Table I1) Compare each model with EWMA98 using the same type of yield change
# Adjust the five p-values and find the 90% confidence set for each panel and period
MODELS <- c("EWMA98", "EWMA94", "GO-GARCH", "EWMA98-C", "EWMA94-C", "COMB-ALL")
LOSS_BP <- lapply(BP$q, daily_loss, y = BP$actual)

panel <- function(q, loss, y) {
  body <- c()

  for (pn in names(PERIODS)) {
    idx <- PERIODS[[pn]]; r <- model_rows(MODELS, idx, q = q, loss = loss, y = y)
    body <- c(body, group(6, sprintf("%s, %s dates", sub("-", "--", pn), format(length(idx), big.mark = ","))),
      sapply(MODELS, function(m) indent(m, standard_cells(r[model == m]))))
  }
  body
}

HEADER <- row("Model", "rTL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)")
write_table("tab_app_bp_maturity.tex", "Maturity forecasts on log-yield and basis-point changes", "tab:app-bp-maturity",
  list(tabular("l r c r r r", HEADER, panel(LOG$q, LOSS, Y), panel_head(6, "Panel A: log-yield changes")),
    tabular("l r c r r r", HEADER, panel(BP$q, LOSS_BP, BP$actual), panel_head(6, "Panel B: basis-point changes"))),
  "Panel B builds the components and the regressand on basis-point changes. Columns as in Table~\\ref{tab:comb}, with rTL relative to EWMA98 in the same panel and \\checkmark{} the 90\\% model confidence set within each panel and period.")

# ---- Table I2: basis-point changes by maturity
# (Table I2, Panels A and B) Report coverage and crossings by maturity for basis-point changes
# (Table I2, Panel C) Compare back-to-back 3M lower-tail violations for both types of yield change
crossing_at <- function(q, idx, j) 100 * mean(vapply(idx, function(t) any(diff(q[t, , j]) < -1e-12), TRUE))
HEAD_MAT <- row("Model", MATURITIES)

body_a <- c(); body_b <- c()
for (pn in names(PERIODS)) {
  idx <- PERIODS[[pn]]; g <- group(6, sprintf("%s, %s dates", sub("-", "--", pn), format(length(idx), big.mark = ",")))
  body_a <- c(body_a, g); body_b <- c(body_b, g)

  for (m in MODELS) {
    cells <- tail_cells(BP$q[[m]], BP$actual, idx)
    body_a <- c(body_a, indent(m, sapply(seq_along(MATURITIES), function(j) { x <- cells[maturity == j]
      sprintf("%s (%d)", counts(sum(rejects(x$uc)), sum(rejects(x$cc)), sum(rejects(x$dq))), sum(passes(x$uc) & passes(x$cc))) })))
    body_b <- c(body_b, indent(m, sapply(seq_along(MATURITIES), function(j) fmt(crossing_at(BP$q[[m]], idx, j), 2))))
  }
}

full <- PERIODS[["2001-2025"]]
cluster_cell <- function(q, y, ti) { y <- y[full, 1]; q <- q[full, ti, 1]; h <- as.integer(y <= q)
  sprintf("%d/%d (%s)", sum(h[-1] == 1 & h[-length(h)] == 1), sum(h), fmt_p(dq_p(y, q, TAUS[ti]))) }

body_c <- c()
for (tr in list(list("Log-yield changes", LOG$q, Y), list("Basis-point changes", BP$q, BP$actual))) {
  body_c <- c(body_c, group(4, tr[[1]]))
  for (m in c("EWMA98", "COMB-ALL", "EWMA94-C")) body_c <- c(body_c, indent(m, sapply(LOWER, function(ti) cluster_cell(tr[[2]][[m]], tr[[3]], ti))))
}

write_table("tab_app_bp_maturity_detail.tex", "Basis-point changes by maturity", "tab:app-bp-maturity-detail",
  list(tabular("l rrrrr", HEAD_MAT, body_a, panel_head(6, "Panel A: UC/CC/DQ rejections and passing cells")),
    tabular("l rrrrr", HEAD_MAT, body_b, panel_head(6, "Panel B: dates with crossing quantiles (\\%)")),
    tabular("l rrr", row("Model", "1\\%", "2.5\\%", "5\\%"), body_c, panel_head(4, "Panel C: violation clustering, 3M, lower tail, 2001--2025"))),
  "Panels A and B use basis-point changes as in Table~\\ref{tab:app-bp-maturity}, Panel B. Panel A counts rejections at 5\\% among the six tail cells of each maturity, with the cells where neither UC nor CC rejects in parentheses. Panel B gives the share of dates with crossing quantiles at that maturity, and Panel C consecutive over all violations with the DQ $p$, as in Table~\\ref{tab:app-comb-caviar}.")
cat("Appendices H and I: H1, I1 and I2 written\n")
