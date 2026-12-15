# Compare how the choice of timing and scale affects EWMA forecasts in both samples
# Section 5.1 (Table 1) and Appendix A (Tables A1-A5)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))

# (Table 1) Test variance and standard deviation using today's or yesterday's values
# EWMA98 uses yesterday's standard deviations
SPECS <- list(
  list(timing = "Contemporaneous", scale = "Variance", key = "EWMA98-var contemporaneous"),
  list(timing = "Contemporaneous", scale = "Standard deviation", key = "EWMA98 contemporaneous"),
  list(timing = "Lagged", scale = "Variance", key = "EWMA98-var lagged"),
  list(timing = "Lagged", scale = "Standard deviation", key = "EWMA98"))

# ---- Table 1
body <- c()
for (pn in c("2001-2019", "2001-2025")) {
  idx <- PERIODS[[pn]]
  body <- c(body, group(6, sprintf("%s, %s forecast dates", sub("-", "--", pn), format(length(idx), big.mark = ","))))

  for (k in seq_along(SPECS)) {
    s <- SPECS[[k]]; r <- model_row(s$key, idx, ref = "EWMA98-var contemporaneous")
    body <- c(body, row(if (k %% 2 == 1) paste0("\\TabIndent ", s$timing) else "", s$scale, fmt(r$rtl, 4),
      counts(r$uc, r$cc, r$dq), r$pass, fmt(r$cross, 2)))
  }
}

write_table("tab_replication_scale.tex", "Regressor timing and scale in the EWMA benchmark", "tab:results-replication-scale",
  list(tabular("ll rrrr", row("Timing", "Regressor", "rTL", "UC/CC/DQ", "Pass", "Cross (\\%)"), body)),
  "rTL is tick loss over the 23 quantiles relative to contemporaneous variances in the same sample, averaged over maturities. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles.")

# ---- Tables A1 and A2: hit rates, 2001-2019
PRW <- readRDS(file.path(DATA_DIR, "prw_published.rds"))
idx <- PERIODS[["2001-2019"]]
hit_cell <- function(rate, p_uc, p_cc) paste0(ifelse(rejects(p_uc), paste0("\\textbf{", fmt(rate, 1), "}"), fmt(rate, 1)),
  ifelse(rejects(p_cc), "$^{\\dagger}$", ""))

hit_table <- function(levels, file, caption, label, note) {
  lev <- TAUS[levels]; body <- c()
  body <- c(body, group(length(levels) + 1, "Published in \\citet{pimentel2022}, EWMA with variance regressors"))
  for (j in seq_along(MATURITIES)) {
    cols <- as.character(100 * lev)
    body <- c(body, indent(MATURITIES[j], hit_cell(PRW$hit_rate[MATURITIES[j], cols], PRW$p_uc[MATURITIES[j], cols], PRW$p_cc[MATURITIES[j], cols])))
  }

  titles <- c("Variance, contemporaneous timing (replication)", "Standard deviation, contemporaneous timing",
    "Variance, lagged timing", "Standard deviation, lagged timing")

  for (k in seq_along(SPECS)) {
    body <- c(body, "\\midrule", group(length(levels) + 1, titles[k]))
    cells <- tail_cells(LOG$q[[SPECS[[k]]$key]], Y, idx, levels)
    for (j in seq_along(MATURITIES)) { x <- cells[maturity == j]
      body <- c(body, indent(MATURITIES[j], hit_cell(x$hit_rate, x$uc, x$cc))) }
  }

  header <- c(sprintf(" & \\multicolumn{%d}{c}{Quantile (\\%%)} \\\\", length(levels)), sprintf("\\cmidrule(lr){2-%d}", length(levels) + 1),
    row("Maturity", formatC(100 * lev, format = "fg")))
  write_table(file, caption, label, list(tabular(paste0("l ", strrep("r ", length(levels))), header, body)), note)
}

NOTE_A <- "Forecasts cover 2001--2019 (4,513 dates), each estimated on the previous 4,000 days. Hit rates are the percentage of dates on which the log-yield change falls below the forecast quantile. Bold marks an unconditional and $^{\\dagger}$ a conditional coverage rejection at 5\\%. The published panel is Table 2 of \\citet{pimentel2022}, with marks from the $p$-values in their Table 3, which cover only the six tail quantiles."
hit_table(which(TAUS <= 0.50 + 1e-9), "P1_scale-timing-hits-w4000-lower.tex", "EWMA hit rates by regressor specification at quantiles 1--50\\%",
  "table:p1-scale-timing-hits-w4000-lower", NOTE_A)
hit_table(which(TAUS >= 0.55 - 1e-9), "P1_scale-timing-hits-w4000-upper.tex", "EWMA hit rates by regressor specification at quantiles 55--99\\%",
  "table:p1-scale-timing-hits-w4000-upper", "Hit rates and marks as in Table~\\ref{table:p1-scale-timing-hits-w4000-lower}.")

# ---- Tables A3 and A4: coverage of the 5% bond Value-at-Risk
# (Tables A3 and A4) Count a violation when the yield change exceeds the forecast 95th percentile
# Count tail levels that pass both UC and CC
# Average the absolute gaps between actual and expected hit rates in each range
GAPS <- list(lower = which(TAUS <= 0.10 + 1e-9), center = which(TAUS >= 0.15 - 1e-9 & TAUS <= 0.85 + 1e-9), upper = which(TAUS >= 0.90 - 1e-9))

coverage_by_maturity <- function(pn, file, label, title, note) {
  idx <- PERIODS[[pn]]; i95 <- level(0.95); body <- c()
  for (j in seq_along(MATURITIES)) {
    if (j > 1) body <- c(body, "\\midrule")
    body <- c(body, group(8, MATURITIES[j]))

    for (s in SPECS) {
      q <- LOG$q[[s$key]][idx, , j]; y <- Y[idx, j]
      p95 <- coverage_p(0.95, y, q[, i95]); hr <- colMeans(y < q)

      pass <- sum(vapply(TAILS, function(ti) { p <- coverage_p(TAUS[ti], y, q[, ti]); passes(p[["UC"]]) && passes(p[["CC"]]) }, TRUE))
      gap <- vapply(GAPS, function(g) 100 * mean(abs(hr[g] - TAUS[g])), 0)
      pb <- function(p) ifelse(p < 0.05, paste0("\\textbf{", fmt_p(p), "}"), fmt_p(p))
      body <- c(body, indent(paste0(s$scale, ", ", tolower(s$timing)), fmt(100 * mean(y > q[, i95]), 2), pb(p95[["UC"]]), pb(p95[["CC"]]),
        pass, fmt(gap, 2)))
    }
  }

  header <- c(" & \\multicolumn{3}{c}{5\\% bond Value-at-Risk} & Tail cells & \\multicolumn{3}{c}{Calibration gap (pp)} \\\\",
    "\\cmidrule(lr){2-4}\\cmidrule(lr){6-8}", row("Regressor and timing", "Viol. (\\%)", "$p_{\\mathrm{UC}}$", "$p_{\\mathrm{CC}}$", "passing", "Lower", "Centre", "Upper"))
  write_table(file, title, label, list(tabular("l rrr c rrr", header, gsub("Standard deviation", "Std.\\\\ dev.", body))), note)
}

coverage_by_maturity("2001-2019", "P1_specification-correction-2019.tex", "table:p1-specification-correction-2019", "EWMA coverage by maturity, 2001--2019",
  "Forecasts cover 2001--2019 (4,513 dates), each estimated on the previous 4,000 days. Viol. is the violation rate of the 5\\% bond Value-at-Risk, and $p_{\\mathrm{UC}}$ and $p_{\\mathrm{CC}}$ are unconditional and conditional coverage $p$-values, in bold below 0.05. Tail cells counts the six tail quantiles passing both tests. The calibration gap is the mean absolute hit-rate deviation in percentage points over 1--10\\%, 15--85\\% and 90--99\\%. Std.\\ dev.\\ is standard deviation.")
coverage_by_maturity("2001-2025", "P1_specification-correction-2025.tex", "table:p1-specification-correction-2025", "EWMA coverage by maturity, 2001--2025",
  "Forecasts cover 2001--2025 (6,023 dates), each estimated on the previous 4,000 days. Viol. is the violation rate of the 5\\% bond Value-at-Risk, and $p_{\\mathrm{UC}}$ and $p_{\\mathrm{CC}}$ are unconditional and conditional coverage $p$-values, in bold below 0.05. Tail cells counts the six tail quantiles passing both tests. The calibration gap is the mean absolute hit-rate deviation in percentage points over 1--10\\%, 15--85\\% and 90--99\\%. Std.\\ dev.\\ is standard deviation.")

# ---- Table A5: bond-return tick loss
# (Table A5) Convert the upper quantile of yield changes to the lower quantile of bond returns
bond_return <- function(y_origin_pct, logchg, months) -(months / 12) * (y_origin_pct / 100) * (exp(logchg) - 1)
ret_act <- sapply(seq_along(MONTHS), function(j) bond_return(LOG$yield_at_origin[, j], Y[, j], MONTHS[j]))
bond_loss <- function(q) sapply(seq_along(MONTHS), function(j) rowSums(sapply(seq_along(TAUS), function(ti)
  tick_loss(ret_act[, j], bond_return(LOG$yield_at_origin[, j], q[, length(TAUS) + 1 - ti, j], MONTHS[j]), TAUS[ti]))))

A5 <- rbindlist(lapply(c(contemporaneous = "contemporaneous", lagged = "lagged"), function(tm) {
  Lv <- bond_loss(LOG$q[[if (tm == "lagged") "EWMA98-var lagged" else "EWMA98-var contemporaneous"]])
  Ls <- bond_loss(LOG$q[[if (tm == "lagged") "EWMA98" else "EWMA98 contemporaneous"]])
  rbindlist(lapply(names(PERIODS), function(pn) { i <- PERIODS[[pn]]
    data.table(timing = tm, period = pn, maturity = MATURITIES, rtl = colSums(Ls[i, ]) / colSums(Lv[i, ]),
      p = vapply(seq_along(MONTHS), function(j) dm_p(Ls[i, j], Lv[i, j]), 0)) }))
}))

A5[, p_holm := holm(p), by = maturity]          # over the four comparisons at each maturity
body <- c()
for (pn in c("2001-2019", "2001-2025")) {
  body <- c(body, group(6, sprintf("%s, %s dates", sub("-", "--", pn), format(length(PERIODS[[pn]]), big.mark = ","))))
  for (tm in c("contemporaneous", "lagged")) { x <- A5[timing == tm & period == pn]
    body <- c(body, indent(paste0(toupper(substring(tm, 1, 1)), substring(tm, 2), " timing"), paste0(fmt(x$rtl, 4), star(x$p_holm)))) }
}

write_table("P1_scale-timing-score-w4000.tex", "Bond-return tick loss of standard deviations against variances", "table:p1-scale-timing-score-w4000",
  list(tabular("l rrrrr", row("Timing", MATURITIES), body)),
  "rTL is the bond-return tick loss over the 23 quantiles with standard-deviation regressors relative to variance regressors under the same timing, so values below one favour standard deviations. $^{*}$ marks a Diebold--Mariano $p<0.05$, Holm-adjusted over the four comparisons at each maturity.")
cat("Section 5.1: Table 1, A1-A5 written\n")
