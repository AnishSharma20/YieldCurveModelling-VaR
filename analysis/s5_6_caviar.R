# Comparing CAViaR with PCA forecasts and test whether adding CAViaR improves COMB-ALL
# Section 5.6 (Table 8) and Appendix F (Tables F1-F3)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
full <- PERIODS[["2001-2025"]]
CAVIAR <- c("CAViaR-SAV", "CAViaR-AS")

LOG$q[["COMB-ALL+CAViaR"]] <- combine(LOG$q, c(COMB_ALL_MEMBERS, CAVIAR))
LOG$q[["COMB-ALL+SAV"]] <- combine(LOG$q, c(COMB_ALL_MEMBERS, "CAViaR-SAV"))
LOG$q[["COMB-ALL+AS"]] <- combine(LOG$q, c(COMB_ALL_MEMBERS, "CAViaR-AS"))
for (m in c("COMB-ALL+CAViaR", "COMB-ALL+SAV", "COMB-ALL+AS")) LOSS[[m]] <- daily_loss(LOG$q[[m]], Y)

# ---- Table 8
# (Table 8) Use Holm's method for the four comparisons with EWMA98
# Include all five COMB-ALL members when finding the 90% confidence set
MODELS <- c("EWMA98", "COMB-ALL", CAVIAR, "COMB-ALL+CAViaR")
r <- model_rows(MODELS, full, mcs_set = unique(c(MODELS, COMB_ALL_MEMBERS)))

by_mat <- rbindlist(lapply(MODELS[-1], function(m) data.table(model = m, maturity = seq_along(MATURITIES),
  rtl = rtl_by_maturity(LOSS[[m]], LOSS$EWMA98, full), p = sapply(seq_along(MATURITIES), function(j) dm_p(LOSS[[m]][full, j], LOSS$EWMA98[full, j])))))
by_mat[, p_holm := holm(p), by = maturity]
body_b <- c(row("EWMA98", rep("1.0000", 5)), sapply(MODELS[-1], function(m) { x <- by_mat[model == m][order(maturity)]; row(m, paste0(fmt(x$rtl, 4), star(x$p_holm))) }))

write_table("tab_caviar.tex", "CAViaR compared with EWMA98", "tab:caviar",
  list(tabular("l r c r r r", row("Model", "rTL", "MCS", "UC/CC/DQ", "Pass", "Cross (\\%)"), sapply(MODELS, function(m) row(m, standard_cells(r[model == m]))), panel_head(6, "Panel A: all maturities")),
    tabular("l rrrrr", row("Model", MATURITIES), body_b, panel_head(6, "Panel B: by maturity"))),
  "Forecasts cover 2001--2025 (6,023 dates). COMB-ALL+CAViaR adds both CAViaR models to COMB-ALL's five members. rTL is tick loss over the 23 quantiles relative to EWMA98, averaged over maturities in Panel A. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 30 tail cells, Pass counts cells where neither UC nor CC rejects, and Cross is the share of dates with crossing quantiles. $^{*}$ marks a Diebold--Mariano $p<0.05$ against EWMA98, Holm-adjusted over the models in the table, and \\checkmark{} the 90\\% model confidence set, which also includes the COMB-ALL members.")

# ---- Table F1: CAViaR against each specification
SPECS <- list(`EWMA98` = "EWMA98", `Univariate models` = c("EWMA94", "GJR-GARCH", "EGARCH", "Component GARCH"),
  `Multivariate models` = c("BEKK", "DCC-GARCH", "GO-GARCH"), `Correlation regressors, six components and combination` = c("EWMA98-C", "EWMA94-C", "EWMA98-6", "COMB-ALL"))
all_specs <- unlist(SPECS, use.names = FALSE)

cmp <- rbindlist(lapply(CAVIAR, function(cv) data.table(caviar = cv, spec = all_specs,
  rtl = sapply(all_specs, function(s) rtl_overall(LOSS[[cv]], LOSS[[s]], full)), p = sapply(all_specs, function(s) dm_p_overall(LOSS[[cv]], LOSS[[s]], full)))))
cmp[, p_holm := holm(p), by = caviar]             # over the 12 specifications

f1_row <- function(s, label) { a <- cmp[caviar == "CAViaR-SAV" & spec == s]; b <- cmp[caviar == "CAViaR-AS" & spec == s]
  row(label, fmt(rtl_overall(LOSS[[s]], LOSS$EWMA98, full), 4), fmt(a$rtl, 4), fmt_p(a$p_holm), fmt(b$rtl, 4), fmt_p(b$p_holm)) }
body <- c(f1_row("EWMA98", "EWMA98"))
for (g in names(SPECS)[-1]) body <- c(body, group(6, g), sapply(SPECS[[g]], function(s) f1_row(s, paste0("\\TabIndent ", s))))

write_table("tab_app_caviar_all.tex", "CAViaR against each PCA--QREG specification", "tab:app-caviar-all",
  list(tabular("l r rr rr", c("    & & \\multicolumn{2}{c}{CAViaR-SAV} & \\multicolumn{2}{c}{CAViaR-AS} \\\\", "    \\cmidrule(lr){3-4}\\cmidrule(l){5-6}",
    row("Specification", "vs EWMA98", "rTL", "$p$", "rTL", "$p$")), body)),
  "2001--2025, 6,023 dates. rTL as in Table~\\ref{tab:vol-model-screen}. vs EWMA98 gives the specification against EWMA98, and the CAViaR columns give CAViaR against the specification with the Diebold--Mariano $p$ Holm-adjusted over the 12 specifications. Standard GARCH is omitted, since its regressors are those of DCC-GARCH. Missing forecasts on one or two days (DCC-GARCH) are carried forward.")

# ---- Table F2: correlations of the daily tick losses
loss_corr_row <- function(label, L, idx) {
  cs <- sapply(CAVIAR, function(cv) range(sapply(COMB_ALL_MEMBERS, function(m) cor(L[[cv]][idx], L[[m]][idx]))))
  pairs <- combn(COMB_ALL_MEMBERS, 2); pc <- apply(pairs, 2, function(p) cor(L[[p[1]]][idx], L[[p[2]]][idx]))
  row(paste0("\\TabIndent ", label), paste0(fmt(cs[1, 1], 3), "--", fmt(cs[2, 1], 3)), paste0(fmt(cs[1, 2], 3), "--", fmt(cs[2, 2], 3)),
    fmt(mean(pc), 3), fmt(min(pc), 3), fmt(cor(L[["CAViaR-SAV"]][idx], L[["CAViaR-AS"]][idx]), 3))
}

MEM <- c(COMB_ALL_MEMBERS, CAVIAR)
body <- c()

for (pn in names(PERIODS)) {
  idx <- PERIODS[[pn]]
  body <- c(body, group(6, sprintf("%s, %s dates", sub("-", "--", pn), format(length(idx), big.mark = ","))))
  for (j in seq_along(MATURITIES)) body <- c(body, loss_corr_row(MATURITIES[j], lapply(LOSS[MEM], function(L) L[, j]), idx))
  body <- c(body, loss_corr_row("3M, lower tail", lapply(MEM, function(m) daily_loss(LOG$q[[m]], Y, LOWER)[, 1]) |> setNames(MEM), idx))
}

write_table("tab_app_caviar_loss_corr.tex", "Daily tick-loss correlations of CAViaR and the COMB-ALL members", "tab:app-caviar-loss-corr",
  list(tabular("l rr rr r", c("    & \\multicolumn{2}{c}{CAViaR with members} & \\multicolumn{2}{c}{Member pairs} & SAV with \\\\", "    \\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    row("Loss series", "SAV", "AS", "Mean", "Min", "AS")), body)),
  "Forecasts cover 2001--2025 (6,023 dates) and 2001--2019 (4,513 dates). Pearson correlations of daily tick losses summed over the 23 quantiles at each maturity, or over the 1, 2.5 and 5\\% quantiles at 3M. CAViaR with members gives the lowest and highest correlation with the five members of COMB-ALL, and Member pairs the mean and minimum over their ten pairs.")

# ---- Table F3: CAViaR as an additional member of COMB-ALL
VARIANTS <- c("COMB-ALL+SAV", "COMB-ALL+AS", "COMB-ALL+CAViaR")
body_a <- c()
for (pn in names(PERIODS)) {
  idx <- PERIODS[[pn]]
  body_a <- c(body_a, group(7, sprintf("%s, %s dates", sub("-", "--", pn), format(length(idx), big.mark = ","))))

  ratios <- rbindlist(lapply(VARIANTS, function(v) data.table(model = v, col = c("3M", "1Y", "All"),
    rtl = c(rtl_by_maturity(LOSS[[v]], LOSS[["COMB-ALL"]], idx)[1:2], rtl_overall(LOSS[[v]], LOSS[["COMB-ALL"]], idx)),
    p = c(dm_p(LOSS[[v]][idx, 1], LOSS[["COMB-ALL"]][idx, 1]), dm_p(LOSS[[v]][idx, 2], LOSS[["COMB-ALL"]][idx, 2]), dm_p_overall(LOSS[[v]], LOSS[["COMB-ALL"]], idx)))))
  ratios[, p_holm := holm(p), by = col]          # over the three variants

  for (m in c("COMB-ALL", VARIANTS)) {
    cells <- tail_cells(LOG$q[[m]], Y, idx)
    tail_counts <- function(lv) { x <- cells[tau %in% TAUS[lv]]; counts(sum(rejects(x$uc)), sum(rejects(x$cc)), sum(rejects(x$dq))) }
    rt <- if (m == "COMB-ALL") rep("1.0000", 3) else { x <- ratios[model == m]; paste0(fmt(x$rtl, 4), star(x$p_holm)) }
    body_a <- c(body_a, indent(sub("COMB-ALL\\+CAViaR", "COMB-ALL+CAViaR", m), rt, tail_counts(LOWER), tail_counts(UPPER), fmt(crossing_pct(LOG$q[[m]], idx), 2)))
  }
}

# (Table F3, Panel B) Count pairs of consecutive violations at each 3M lower-tail quantile
# Show each count alongside the total violations and the DQ p-value
cluster_cell <- function(m, ti) { y <- Y[full, 1]; q <- LOG$q[[m]][full, ti, 1]; h <- as.integer(y <= q)
  sprintf("%d/%d (%s)", sum(h[-1] == 1 & h[-length(h)] == 1), sum(h), fmt_p(dq_p(y, q, TAUS[ti]))) }
body_b <- sapply(c("COMB-ALL", VARIANTS, CAVIAR), function(m) row(m, sapply(LOWER, function(ti) cluster_cell(m, ti))))

write_table("tab_app_comb_caviar.tex", "CAViaR as an additional member of COMB-ALL", "tab:app-comb-caviar",
  list(tabular("l rrr rr r", c("    & \\multicolumn{3}{c}{rTL vs COMB-ALL} & \\multicolumn{2}{c}{UC/CC/DQ} & \\\\", "    \\cmidrule(lr){2-4}\\cmidrule(lr){5-6}",
    row("Model", "3M", "1Y", "All", "Lower", "Upper", "Cross (\\%)")), body_a, panel_head(7, "Panel A: against COMB-ALL")),
    tabular("l rrr", row("Model", "1\\%", "2.5\\%", "5\\%"), body_b, panel_head(4, "Panel B: violation clustering, 3M, lower tail, 2001--2025"))),
  "rTL is tick loss over the 23 quantiles relative to COMB-ALL, and All averages the maturities. UC/CC/DQ count unconditional coverage, conditional coverage and dynamic quantile rejections at 5\\% in the 15 cells of each tail, and Cross is the share of dates with crossing quantiles. Panel B gives the number of violations that follow a violation on the previous day over the total number of violations, with the dynamic quantile $p$-value in parentheses. $^{*}$ marks a Diebold--Mariano $p<0.05$, Holm-adjusted over the three variants.")
cat("Section 5.6: Table 8, F1-F3 written\n")
