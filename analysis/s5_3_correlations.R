# Comparing forecasts with and without factor correlations
# Section 5.3 (Table 3) and Appendix C (Tables C1-C4)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
full <- PERIODS[["2001-2025"]]

# ---- Table 3
MODELS <- c("EWMA98", "EWMA94", "EWMA98-C", "EWMA94-C")
r <- model_rows(MODELS, full)
write_table("tab_corr_main.tex", "Accuracy, calibration and crossing with and without correlation regressors", "tab:corr-main",
  list(tabular("l r c r r r", row("Model", "rTL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)"), sapply(MODELS, function(m) row(m, standard_cells(r[model == m]))))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL is tick loss over the 23 quantiles relative to EWMA98, averaged over maturities. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles. $^{*}$ marks a Diebold--Mariano $p<0.05$ against EWMA98, Holm-adjusted over the models in the table, and \\checkmark{} the 90\\% model confidence set.")

# (Table C1) Sort each model's quantiles before averaging them for COMB-ALL
# For the DM test, divide losses by the benchmark's mean loss at each maturity
sort_quantiles <- function(q) { for (j in seq_len(dim(q)[3])) q[, , j] <- t(apply(q[, , j], 1, sort)); q }
SORTED <- lapply(LOG$q[COMB_ALL_MEMBERS], sort_quantiles)
SORTED[["COMB-ALL"]] <- combine(SORTED, COMB_ALL_MEMBERS)

dm_p_scaled <- function(La, Lb, idx) { s <- colMeans(Lb[idx, ]); dm_p(rowSums(sweep(La[idx, ], 2, s, "/")), rowSums(sweep(Lb[idx, ], 2, s, "/"))) }
PAIRS <- list(c("EWMA98-C", "EWMA98"), c("EWMA94-C", "EWMA94"), c("COMB-ALL", "EWMA98"))
body <- c()

for (pn in names(PERIODS)) {
  idx <- PERIODS[[pn]]; body <- c(body, group(6, sub("-", "--", pn)))

  for (pr in PAIRS) for (version in c("raw", "sorted")) {
    q <- if (version == "raw") LOG$q else SORTED
    La <- daily_loss(q[[pr[1]]], Y); Lb <- daily_loss(q[[pr[2]]], Y); cs <- coverage_summary(tail_cells(q[[pr[1]]], Y, idx))
    label <- if (version == "raw") paste0("\\TabIndent ", pr[1], " against ", pr[2]) else ""
    body <- c(body, row(label, version, fmt(rtl_overall(La, Lb, idx), 4), fmt_p(dm_p_scaled(La, Lb, idx)), counts(cs$uc, cs$cc), fmt(crossing_pct(q[[pr[1]]], idx), 2)))
  }
}

write_table("tab_app_rearrange.tex", "Correlation models and COMB-ALL with sorted quantiles", "tab:app-rearrange",
  list(tabular("l l r r r r", row("Comparison", "Quantiles", "Ratio", "$p$", "UC/CC", "Cross (\\%)"), body)),
  "Ratio is the tick loss of the first model over the 23 quantiles relative to the second, with an unadjusted Diebold--Mariano $p$-value. Sorting orders each day's quantiles at each maturity \\citep{chernozhukov2010}. UC/CC count unconditional and conditional coverage rejections at 5\\% among the 30 tail cells for the first model, and Cross is the share of dates with a quantile crossing at any maturity.")

# ---- Table C2: diagnostics of the correlation regressors
PAIRS2 <- list(c("EWMA98-C", "EWMA98"), c("EWMA94-C", "EWMA94"))

# (Table C2, Panel A) Compare tail losses by maturity and report DM tests without adjusting the p-values
TAIL_SETS <- list(`Six tails` = TAILS, `Lower tail` = LOWER, `Upper tail` = UPPER)
body_a <- c()

for (pr in PAIRS2) {
  body_a <- c(body_a, group(7, paste(pr[1], "against", pr[2])))
  for (s in names(TAIL_SETS)) {
    A <- daily_loss(LOG$q[[pr[1]]], Y, TAIL_SETS[[s]])[full, ]; B <- daily_loss(LOG$q[[pr[2]]], Y, TAIL_SETS[[s]])[full, ]
    r <- colSums(A) / colSums(B); p <- c(sapply(seq_along(MATURITIES), function(j) dm_p(A[, j], B[, j])), dm_p(rowMeans(A), rowMeans(B)))
    body_a <- c(body_a, indent(s, paste0(fmt(c(r, mean(r)), 4), star(p))))
  }
}

# (Table C2, Panel B) Count extra UC and CC rejections across maturities for each tail level
reject_counts <- function(m) tail_cells(LOG$q[[m]], Y, full)[, .(uc = sum(rejects(uc)), cc = sum(rejects(cc))), by = tau]
body_b <- sapply(PAIRS2, function(pr) { a <- reject_counts(pr[1]); b <- reject_counts(pr[2])
  du <- a$uc - b$uc; dc <- a$cc - b$cc
  row(paste(pr[1], "against", pr[2]), paste0(signed_int(du), "/", signed_int(dc)), paste0(signed_int(sum(du)), "/", signed_int(sum(dc)))) })

# (Table C2, Panel C) Calculate the standard deviation of each correlation coefficient across windows
# Average these standard deviations for all maturities and for 3M alone
CO <- readRDS(file.path(DATA_DIR, "corr_coefficients.rds"))
coef_sd <- function(m, mats) sapply(seq_along(CO$taus), function(k) mean(sapply(mats, function(j) sapply(1:3, function(g) sd(CO$coef[[m]][full, k, j, g], na.rm = TRUE)))))
body_c <- c(group(6, "Mean over the five maturities"), sapply(c("EWMA98-C", "EWMA94-C"), function(m) indent(m, fmt(coef_sd(m, 1:5), 4))),
  group(6, "3M"), sapply(c("EWMA98-C", "EWMA94-C"), function(m) indent(m, fmt(coef_sd(m, 1), 4))))

# (Table C2, Panel D) Check how closely each factor correlation follows the previous day's value
# Estimate how many days it takes for a shock's effect to halve
RHO <- readRDS(file.path(DATA_DIR, "factor_correlations.rds"))$rho
body_d <- sapply(c("98", "94"), function(l) { phi <- sapply(c("12", "13", "23"), function(pr) { x <- RHO[full, paste0("rho", pr, "_", l)]; cor(x[-1], x[-length(x)]) })
  row(sprintf("$\\lambda=0.%s$", l), fmt(phi, 4), fmt(log(0.5) / log(phi), 0)) })

# (Table C2, Panel E) Count extra crossings in the lower tail, middle and upper tail
crossings <- function(m, pairs) sum(sapply(pairs, function(k) sum(LOG$q[[m]][full, k + 1, ] - LOG$q[[m]][full, k, ] < -1e-12)))
GROUPS <- list(lower = which(TAUS[-1] <= 0.05 + 1e-9), middle = which(TAUS[-length(TAUS)] >= 0.10 - 1e-9 & TAUS[-1] <= 0.90 + 1e-9), upper = which(TAUS[-length(TAUS)] >= 0.95 - 1e-9))
body_e <- sapply(PAIRS2, function(pr) row(paste(pr[1], "against", pr[2]), sapply(GROUPS, function(g) signed_int(crossings(pr[1], g) - crossings(pr[2], g)))))

write_table("tab_app_corr_diag.tex", "Diagnostics of the correlation regressors", "tab:app-corr-diag",
  list(tabular("l rrrrr r", row("", MATURITIES, "Mean"), body_a, panel_head(7, "Panel A: tail tick loss")),
    tabular("l rrr rrr r", c(" & \\multicolumn{3}{c}{Lower tail} & \\multicolumn{3}{c}{Upper tail} & \\\\", row("Comparison", "1\\%", "2.5\\%", "5\\%", "95\\%", "97.5\\%", "99\\%", "Sum")), body_b, panel_head(8, "Panel B: additional coverage rejections (UC/CC)")),
    tabular("l rrrrr", row("Model", "1\\%", "5\\%", "50\\%", "95\\%", "99\\%"), body_c, panel_head(6, "Panel C: coefficient variability")),
    tabular("l rrr rrr", c(" & \\multicolumn{3}{c}{AR(1)} & \\multicolumn{3}{c}{Half-life (days)} \\\\", row("Decay", "$\\rho_{12}$", "$\\rho_{13}$", "$\\rho_{23}$", "$\\rho_{12}$", "$\\rho_{13}$", "$\\rho_{23}$")), body_d, panel_head(7, "Panel D: persistence of the factor correlations")),
    tabular("l rrr", row("Comparison", "Lower tail (1--5\\%)", "Middle (10--90\\%)", "Upper tail (95--99\\%)"), body_e, panel_head(4, "Panel E: additional quantile crossings"))),
  "Forecasts cover 2001--2025 (6,023 dates). Each correlation model is compared with its counterpart without correlations. Panel A gives tick-loss ratios, with $^{*}$ marking an unadjusted two-sided Diebold--Mariano $p<0.05$. Panels B and E sum the additional unconditional/conditional coverage rejections and crossings of adjacent quantiles over the maturities. Panel C uses rolling 4,000-day windows. The half-life is $\\ln 0.5/\\ln\\phi$ trading days, with $\\phi$ the AR(1) coefficient.")

# ---- Tables C3 and C4: hit rates with and without correlations
hit_cell <- function(rate, p_uc, p_cc) paste0(ifelse(rejects(p_uc), paste0("\\textbf{", fmt(rate, 1), "}"), fmt(rate, 1)), ifelse(rejects(p_cc), "$^{\\dagger}$", ""))

hit_table <- function(levels, file, caption, label) {
  body <- c()
  for (m in MODELS) {
    if (length(body)) body <- c(body, "\\midrule")
    body <- c(body, group(length(levels) + 1, m)); cells <- tail_cells(LOG$q[[m]], Y, full, levels)
    for (j in seq_along(MATURITIES)) { x <- cells[maturity == j]; body <- c(body, indent(MATURITIES[j], hit_cell(x$hit_rate, x$uc, x$cc))) }
  }

  header <- c(sprintf(" & \\multicolumn{%d}{c}{Quantile (\\%%)} \\\\", length(levels)), sprintf("\\cmidrule(lr){2-%d}", length(levels) + 1), row("Maturity", formatC(100 * TAUS[levels], format = "fg")))
  write_table(file, caption, label, list(tabular(paste0("l ", strrep("r ", length(levels))), header, body)),
    "Forecasts cover 2001--2025 (6,023 dates). Hit rates are the percentage of dates on which the log-yield change falls below the forecast quantile. Bold marks an unconditional and $^{\\dagger}$ a conditional coverage rejection at 5\\%.")
}

hit_table(which(TAUS <= 0.50 + 1e-9), "tab_app_corr_hits_lower.tex", "Hit rates with and without correlations at quantiles 1--50\\%", "tab:app-corr-hits-lower")
hit_table(which(TAUS >= 0.55 - 1e-9), "tab_app_corr_hits_upper.tex", "Hit rates with and without correlations at quantiles 55--99\\%", "tab:app-corr-hits-upper")
cat("Section 5.3: Table 3, C1-C4 written\n")
