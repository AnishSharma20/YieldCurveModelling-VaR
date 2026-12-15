# Compare COMB-ALL with its members and smaller combinations
# Section 5.4 (Tables 4-6) and Appendix D (Tables D1-D4)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
MODELS <- c("EWMA98", "EWMA94", "GO-GARCH", "EWMA98-C", "EWMA94-C", "COMB-ALL")

# (Table 4 and Table D1, Panel A) Adjust the five p-values against EWMA98 and find the MCS for all six models
# Keep the original DM p-values for comparisons with COMB-ALL
comb_rows <- function(idx) {
  r <- model_rows(MODELS, idx)
  r[, p_comb := sapply(model, function(m) if (m == "COMB-ALL") NA_real_ else dm_p_overall(LOSS[[m]], LOSS[["COMB-ALL"]], idx))]

  sapply(MODELS, function(m) { x <- r[model == m]
    row(m, paste0(fmt(x$rtl, 4), star(x$p_holm)), if (m == "COMB-ALL") "--" else fmt_p(x$p_comb), tick(x$mcs), counts(x$uc, x$cc, x$dq), x$pass, fmt(x$cross, 2)) })
}
HEADER_4 <- row("Model", "rTL", "$p$ vs COMB-ALL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)")

# (Table 5 and Table D1, Panel B) Compare tail losses and coverage for COMB-ALL and EWMA98 at each maturity
# Use Holm's method for the ten tests across five maturities and two tails
tail_rows <- function(idx) {
  pass_by <- function(m, levels) { x <- tail_cells(LOG$q[[m]], Y, idx, levels); x[, .(pass = sum(passes(uc) & passes(cc))), by = maturity]$pass }

  res <- lapply(list(lower = LOWER, upper = UPPER), function(lv) {
    A <- daily_loss(LOG$q[["COMB-ALL"]], Y, lv)[idx, ]; B <- daily_loss(LOG$q$EWMA98, Y, lv)[idx, ]
    list(rtl = colSums(A) / colSums(B), p = sapply(seq_along(MATURITIES), function(j) dm_p(A[, j], B[, j])),
      e = pass_by("EWMA98", lv), c = pass_by("COMB-ALL", lv)) })
  ph <- holm(c(res$lower$p, res$upper$p)); ph <- list(lower = ph[1:5], upper = ph[6:10])

  body <- sapply(seq_along(MATURITIES), function(j) row(MATURITIES[j],
    paste0(fmt(res$lower$rtl[j], 4), star(ph$lower[j])), paste0(res$lower$e[j], "/", res$lower$c[j]),
    paste0(fmt(res$upper$rtl[j], 4), star(ph$upper[j])), paste0(res$upper$e[j], "/", res$upper$c[j])))
  c(body, "    \\midrule", row("All maturities", "", paste0(sum(res$lower$e), "/", sum(res$lower$c)), "", paste0(sum(res$upper$e), "/", sum(res$upper$c))))
}
HEADER_5 <- c(" & \\multicolumn{2}{c}{Lower tail} & \\multicolumn{2}{c}{Upper tail} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(l){4-5}",
  row("Maturity", "rTL", "Cells (E/C)", "rTL", "Cells (E/C)"))

full <- PERIODS[["2001-2025"]]; prw <- PERIODS[["2001-2019"]]
write_table("tab_comb.tex", "COMB-ALL compared with its members", "tab:comb", list(tabular("l r r c r r r", HEADER_4, comb_rows(full))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL is tick loss over the 23 quantiles relative to EWMA98, averaged over maturities. $p$ vs COMB-ALL is an unadjusted Diebold--Mariano $p$-value. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles. $^{*}$ marks a Diebold--Mariano $p<0.05$ against EWMA98, Holm-adjusted over the five alternatives, and \\checkmark{} the 90\\% model confidence set.")
write_table("tab_comb_tail.tex", "COMB-ALL relative to EWMA98 by tail", "tab:comb-tail", list(tabular("l rr rr", HEADER_5, tail_rows(full))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL is the tick loss of COMB-ALL relative to EWMA98 over the 1, 2.5 and 5\\% quantiles (lower tail) or the 95, 97.5 and 99\\% quantiles (upper tail). E/C counts the cells where neither the unconditional nor the conditional coverage test rejects for EWMA98 and COMB-ALL, out of three per maturity and tail. $^{*}$ marks a Diebold--Mariano $p<0.05$, Holm-adjusted over the ten tests.")

write_table("tab_app_2019.tex", "Correlation regressors and COMB-ALL, 2001--2019", "tab:app-2019",
  list(tabular("l r r c r r r", HEADER_4, comb_rows(prw), panel_head(7, "Panel A: all maturities")),
    tabular("l rr rr", HEADER_5, tail_rows(prw), panel_head(5, "Panel B: COMB-ALL by tail"))),
  "Forecasts cover 2001--2019 (4,513 dates). Panel A has the columns of Table~\\ref{tab:comb} and Panel B those of Table~\\ref{tab:comb-tail}, with the same tests.")

# ---- Table 6 and D2: all 26 combinations of the COMB-ALL members
# (Tables 6 and D2) For each test, find the member with the fewest rejections
# A negative difference means the combination had even fewer
OLD_ORDER <- list(c("EWMA98", "EWMA94", "GO-GARCH"), c("EWMA98-C", "EWMA94-C", "GO-GARCH"),
  c("EWMA98", "EWMA94-C", "GO-GARCH"), c("EWMA98-C", "EWMA94", "GO-GARCH"), c("EWMA98", "EWMA94-C"),
  c("EWMA98-C", "EWMA94"), c("EWMA98", "GO-GARCH"), c("EWMA94", "GO-GARCH"), c("EWMA98-C", "GO-GARCH"),
  c("EWMA94-C", "GO-GARCH"), c("EWMA98", "EWMA94"), c("EWMA98-C", "EWMA94-C"))

key <- function(m) paste(sort(m), collapse = "+")
ALL <- unlist(lapply(5:2, function(k) combn(COMB_ALL_MEMBERS, k, simplify = FALSE)), recursive = FALSE)
old_pos <- vapply(ALL, function(m) { p <- match(key(m), vapply(OLD_ORDER, key, "")); if (is.na(p)) 100L else p }, 0L)
left_out <- vapply(ALL, function(m) if (length(m) == 4) match(setdiff(COMB_ALL_MEMBERS, m), COMB_ALL_MEMBERS) else 0L, 0L)
COMBOS <- ALL[order(-lengths(ALL), left_out, old_pos, seq_along(ALL))]

label_of <- function(m) {
  if (length(m) == 5) return("COMB-ALL")
  if (length(m) == 4) return(paste("COMB-ALL without", setdiff(COMB_ALL_MEMBERS, m)))
  p <- match(key(m), vapply(OLD_ORDER, key, ""))
  if (!is.na(p)) return(paste(OLD_ORDER[[p]], collapse = ", "))
  paste(intersect(c("EWMA98", "EWMA98-C", "EWMA94", "EWMA94-C", "GO-GARCH"), m), collapse = ", ")
}

SIZE_GROUP <- c("4" = "Four members", "3" = "Three members", "2" = "Two members")
QC <- lapply(COMBOS, function(m) combine(LOG$q, m)); LC <- lapply(QC, daily_loss, y = Y)
member_tests <- lapply(PERIODS, function(idx) lapply(setNames(COMB_ALL_MEMBERS, COMB_ALL_MEMBERS), function(m) {
  x <- coverage_summary(tail_cells(LOG$q[[m]], Y, idx)); c(x$uc, x$cc, x$dq) }))
diff_cell <- function(x) if (x == 0) "0" else paste0("$", if (x > 0) "+" else "-", abs(x), "$")

subset_rows <- function(pn) {
  idx <- PERIODS[[pn]]; body <- c()
  for (k in seq_along(COMBOS)) {
    mem <- COMBOS[[k]]; n <- length(mem)
    cs <- coverage_summary(tail_cells(QC[[k]], Y, idx)); comb <- c(cs$uc, cs$cc, cs$dq)
    mins <- do.call(pmin, member_tests[[pn]][mem]); d <- comb - mins

    outcome <- if (all(d <= 0) && any(d < 0)) "Improved" else if (any(d < 0) && any(d > 0)) "Mixed" else if (any(d > 0)) "Worse" else "Unchanged"
    if (n < 5 && length(COMBOS[[k - 1]]) != n) body <- c(body, group(7, SIZE_GROUP[[as.character(n)]]))
    cells <- c(fmt(rtl_overall(LC[[k]], LOSS$EWMA98, idx), 4), counts(comb), counts(mins),
      paste(sapply(d, diff_cell), collapse = "/"), outcome, fmt(crossing_pct(QC[[k]], idx), 2))
    body <- c(body, if (n == 5) row(label_of(mem), cells) else indent(label_of(mem), cells))
  }
  body
}

HEADER_6 <- c("    & & \\multicolumn{4}{c}{UC/CC/DQ} & Cross \\\\", "    \\cmidrule(lr){3-6}", row("Members", "rTL", "Comb.", "Min.", "Diff.", "Outcome", "(\\%)"))
write_table("tab_comb_subsets.tex", "Equal-weight combinations of the COMB-ALL members", "tab:comb-subsets",
  list(tabular("l r ccc l r", HEADER_6, subset_rows("2001-2025"))),
  "Forecasts cover 2001--2025 (6,023 dates). rTL, UC/CC/DQ and Cross as in Table~\\ref{tab:vol-model-screen}. COMB-ALL without a model is the equal-weight combination of the other four members. Comb. refers to the combination. Min. is the lowest number of rejections among its members, determined separately for each test. Diff. is Comb. minus Min. for each test, so a negative value means fewer rejections than the best member. Outcome is Improved when the combination has no more rejections than Min. in any test and fewer in at least one, Mixed when it has fewer in some tests and more in others, and Worse when it has more in at least one test and fewer in none. Results for 2001--2019 are in Table~\\ref{tab:app-comb-subsets-2019}.")

write_table("tab_app_comb_subsets_2019.tex", "Forecast combinations with and without correlation models, 2001--2019", "tab:app-comb-subsets-2019",
  list(tabular("l r ccc l r", HEADER_6, subset_rows("2001-2019"))),
  "Forecasts cover 2001--2019 (4,513 dates). Columns as in Table~\\ref{tab:comb-subsets}.")

# ---- Table D3: daily offsetting in the 26 combinations
# (Table D3) Excess violations are the observed rate minus the expected rate
# Offset is the combined rate minus the average member rate
# Split is the share of days when only some models have a violation
# For pairs, Beyond is the combined forecast's violation rate on those days
# Gain is 100 times the drop in rTL from the member average, using four decimals

violated <- function(q, y, ti, j, idx) if (TAUS[ti] < 0.5) y[idx, j] < q[idx, ti, j] else y[idx, j] > q[idx, ti, j]
nominal <- function(ti) if (TAUS[ti] < 0.5) TAUS[ti] else 1 - TAUS[ti]
excess_cells <- function(q, y, idx) sapply(seq_len(ncol(y)), function(j) vapply(TAILS, function(ti) 100 * (mean(violated(q, y, ti, j, idx)) - nominal(ti)), 0))
m2 <- function(x) sprintf("$%.2f$", x)

body <- c()
for (pn in names(PERIODS)) {
  idx <- PERIODS[[pn]]
  body <- c(body, if (length(body)) "    \\midrule", group(7, sub("-", "--", pn)))

  for (k in seq_along(COMBOS)) {
    mem <- COMBOS[[k]]; n <- length(mem)
    avg <- mean(vapply(mem, function(m) mean(excess_cells(LOG$q[[m]], Y, idx)), 0)); cmb <- mean(excess_cells(QC[[k]], Y, idx))
    split <- c(); beyond <- c()

    for (j in seq_along(MATURITIES)) for (ti in TAILS) {
      V <- sapply(mem, function(m) violated(LOG$q[[m]], Y, ti, j, idx)); s <- rowSums(V) > 0 & rowSums(V) < n
      split <- c(split, 100 * mean(s)); if (n == 2) beyond <- c(beyond, mean(violated(QC[[k]], Y, ti, j, idx)[s]))
    }

    gain <- 100 * (mean(round(vapply(mem, function(m) rtl_overall(LOSS[[m]], LOSS$EWMA98, idx), 0), 4)) - round(rtl_overall(LC[[k]], LOSS$EWMA98, idx), 4))
    if (n < 5 && length(COMBOS[[k - 1]]) != n) body <- c(body, sprintf("    \\multicolumn{7}{@{}l}{\\TabIndent\\TabItalic{%s}} \\\\", SIZE_GROUP[[as.character(n)]]))
    body <- c(body, row(paste0("\\TabIndent", if (n < 5) "\\TabIndent" else "", " ", label_of(mem)), m2(avg), m2(cmb - avg), m2(cmb),
      fmt(mean(split), 2), if (n == 2) fmt(100 * mean(beyond), 0) else "--", fmt(gain, 2)))
  }
}

write_table("tab_app_comb_offset.tex", "Daily offsetting in the forecast combinations", "tab:app-comb-split",
  list(tabular("l rrr rr r", c("    & \\multicolumn{3}{c}{Excess violations (pp)} & & & \\\\", "    \\cmidrule(lr){2-4}",
    row("Members", "Avg.", "Offset", "Comb.", "Split (\\%)", "Beyond (\\%)", "Gain")), body)),
  "Log-yield changes. The combinations are named and ordered as in Table~\\ref{tab:comb-subsets}. Excess violations are the share of dates on which the realised change falls below a lower-tail quantile or above an upper-tail quantile, minus the nominal share, in percentage points, averaged over the 30 tail cells. Avg. is the mean over the members, Comb. the value for the equal-weight combination and Offset the difference Comb. minus Avg. Split is the share of dates on which some but not all members are violated, averaged over the tail cells. Beyond is, for pairs, the share of these dates on which the outcome lies beyond the midpoint of the two quantiles, so that the combination is violated. With three or more members, the members can disagree in several ways, so Beyond is reported for pairs only. Gain is the mean rTL of the members minus the rTL of the combination, multiplied by 100 (Tables~\\ref{tab:comb}, \\ref{tab:comb-subsets}, \\ref{tab:app-2019} and~\\ref{tab:app-comb-subsets-2019}). Excess violations by maturity are in Table~\\ref{tab:app-comb-maturity}. Columns may not add up because of rounding.",
  setup = "\\TabSetup\\footnotesize\\renewcommand{\\arraystretch}{0.96}")

# ---- Table D4: excess violations by maturity, 2001-2025
# (Table D4) Average excess violation rates over six tail quantiles, then over the five maturities
signed2 <- function(x) { s <- sprintf("%.2f", x); if (s %in% c("0.00", "-0.00")) "0.00" else paste0("$", s, "$") }

body <- c()
for (tr in list(list("Log-yield changes", LOG$q, Y), list("Basis-point changes", BP$q, BP$actual))) {
  body <- c(body, if (length(body)) "    \\midrule", group(7, tr[[1]]))
  for (m in MODELS) { e <- colMeans(excess_cells(tr[[2]][[m]], tr[[3]], full))
    body <- c(body, indent(m, sapply(c(e, mean(e)), signed2))) }
}

write_table("tab_app_comb_maturity.tex", "Excess violations by maturity, 2001--2025", "tab:app-comb-maturity",
  list(tabular("l rrrrr r", row("Model", MATURITIES, "All"), body)),
  "Excess violations as in Table~\\ref{tab:app-comb-split}, averaged over the six tail quantiles at each maturity. Basis-point changes as in Table~\\ref{tab:app-bp-maturity}. Columns may not add up because of rounding.")
cat("Section 5.4: Tables 4, 5, 6 and D1-D4 written\n")
