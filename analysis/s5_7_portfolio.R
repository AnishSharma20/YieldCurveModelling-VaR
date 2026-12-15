# Compare portfolio VaR forecasts with historical simulation
# Section 5.7 (Tables 9 and 10) and Appendix G (Table G1)

source(file.path(Sys.getenv("VAR_ROOT", "."), "analysis", "00_common.R"))
source(file.path(ROOT, "R", "portfolio.R"))

FORECASTS <- portfolio_forecasts()
ret <- PORT$return; ALPHAS <- PORT$alphas

ORDER <- list(`Historical Simulation benchmarks` = c("HS h=250", "HS h=4000"),
  `Bottom-up forecasts, log-yield changes` = c("Bottom-up log EWMA98", "Bottom-up log COMB-ALL"),
  `Bottom-up forecasts, basis-point changes` = c("Bottom-up diff EWMA98", "Bottom-up diff COMB-ALL"),
  `Direct forecasts, log-yield changes` = c("Direct log EWMA98", "Direct log COMB-ALL"),
  `Direct forecasts, basis-point changes` = c("Direct diff EWMA98", "Direct diff COMB-ALL"))
label <- function(f) { if (f == "HS h=250") return("$h=250$"); if (f == "HS h=4000") return("$h=4{,}000$"); sub(".* ", "", f) }

# ---- Table 9
# (Table 9) Report violation rates, rejected tests and average tick loss
# At each VaR level, adjust the nine DM p-values against 250-day historical simulation
stats <- rbindlist(lapply(seq_along(ALPHAS), function(i) { a <- ALPHAS[i]
  L250 <- tick_loss(ret, FORECASTS[["HS h=250"]][, i], a)
  rbindlist(lapply(names(FORECASTS), function(f) { v <- FORECASTS[[f]][, i]; L <- tick_loss(ret, v, a); h <- as.integer(ret < v)
    data.table(alpha = a, forecast = f, viol = 100 * mean(h), uc = kupiec_p(h, a), cc = cc_p_continuity(h, a), dq = dq_p(ret, v, a),
      loss = 1e4 * mean(L), p = if (f == "HS h=250") NA_real_ else dm_p(L, L250)) })) }))

stats[, p_holm := holm(p), by = alpha]
stats[, rejections := mapply(function(u, c, d) { x <- c("UC", "CC", "DQ")[c(rejects(u), rejects(c), rejects(d))]; if (length(x)) paste(x, collapse = ", ") else "None" }, uc, cc, dq)]
LEVELS <- c(0.05, 0.025, 0.01)
body_a <- c(); body_b <- c()

for (g in names(ORDER)) {
  body_a <- c(body_a, group(7, g)); body_b <- c(body_b, group(7, g))
  for (f in ORDER[[g]]) {
    x <- stats[forecast == f][match(LEVELS, alpha)]
    body_a <- c(body_a, indent(label(f), as.vector(rbind(fmt(x$viol, 2), x$rejections))))
    body_b <- c(body_b, indent(label(f), as.vector(rbind(fmt(x$loss, 3), fmt_p(x$p_holm)))))
  }
}

HEAD <- " & \\multicolumn{2}{c}{95\\% VaR} & \\multicolumn{2}{c}{97.5\\% VaR} & \\multicolumn{2}{c}{99\\% VaR} \\\\"
write_table("tab_portfolio_direct.tex", "Portfolio Value-at-Risk against Historical Simulation", "tab:bu",
  list(tabular("l rl rl rl", c(HEAD, row("Forecast", "Viol.\\ (\\%)", "Rejections", "Viol.\\ (\\%)", "Rejections", "Viol.\\ (\\%)", "Rejections")), body_a, panel_head(7, "Panel A: coverage")),
    tabular("l rr rr rr", c(HEAD, row("Forecast", "TL", "$p_{\\mathrm{DM}}$", "TL", "$p_{\\mathrm{DM}}$", "TL", "$p_{\\mathrm{DM}}$")), body_b, panel_head(7, "Panel B: forecast accuracy"))),
  "Forecasts cover 2001--2025 (6,023 dates). Viol. is the violation rate, and Rejections lists the unconditional coverage (UC), conditional coverage (CC) and dynamic quantile (DQ) tests that reject at 5\\%. TL is mean tick loss in units of $10^{-4}$, and $p_{\\mathrm{DM}}$ is the Diebold--Mariano $p$-value against 250-day Historical Simulation, Holm-adjusted over the nine comparisons at each VaR level.")

# ---- Table 10: Basel daily capital charge
CH <- rbindlist(lapply(names(FORECASTS), function(f) cbind(forecast = f, as.data.table(capital_charge(-100 * FORECASTS[[f]][, 1], 100 * ret)))))
direct_of <- function(f) if (grepl("^Bottom-up", f)) sub("Bottom-up", "Direct", f) else NA
body <- c()

for (g in names(ORDER)) {
  body <- c(body, group(7, g))
  for (f in ORDER[[g]]) { x <- CH[forecast == f]; d <- direct_of(f)
    vs_direct <- if (is.na(d)) NA else 100 * (x$charge / CH[forecast == d]$charge - 1)
    vs_hs <- if (f == "HS h=250") NA else 100 * (x$charge / CH[forecast == "HS h=250"]$charge - 1)
    body <- c(body, indent(label(f), fmt(x$charge, 2), signed(vs_direct), signed(vs_hs), fmt(x$green, 1), fmt(x$yellow, 1), fmt(x$red, 1))) }
}

write_table("tab_capital_charges.tex", "Basel daily capital charge for the 99\\% portfolio Value-at-Risk", "tab:capital-charges",
  list(tabular("l r rr rrr", c("    & Charge & \\multicolumn{2}{c}{Difference (\\%)} & \\multicolumn{3}{c}{Days in zone (\\%)} \\\\", "    \\cmidrule(lr){3-4}\\cmidrule(l){5-7}",
    row("Forecast", "(\\%)", "vs direct", "vs $h=250$", "Green", "Yellow", "Red")), body)),
  "Charges cover 2002--2025, after 250 warm-up days. Charge is the mean daily capital charge as a percentage of portfolio value. Difference is the percentage change in mean charge relative to the same model on the direct route under the same transformation (vs direct) and relative to 250-day Historical Simulation (vs $h=250$). Days in zone are the shares of days in the Basel green, yellow and red zones (Section~\\ref{sec:method-capital}).")

# ---- Table G1: lookback of Historical Simulation
# (Table G1) Use the same dates in 1993-2025 for all windows up to 2,000 days
# Use the paper's 2001-2025 forecast dates for the 4,000-day window
H <- c(63, 125, 200, 250, 300, 350, 450, 500, 550, 600, 650, 700, 750, 1000, 1500, 2000)
r <- PORT$history$return; days <- (max(H) + 1L):length(r)

sweep_row <- function(h, y, v) { p <- coverage_p(0.05, y, v)
  row(format(h, big.mark = ","), fmt(100 * mean(y < v), 2), fmt_p(p[["UC"]]), fmt_p(p[["CC"]]), fmt(1e4 * mean(tick_loss(y, v, 0.05)), 3),
    if (passes(p[["UC"]]) && passes(p[["CC"]])) "pass" else "fail") }
body <- c(sapply(H, function(h) sweep_row(h, r[days], historical_simulation(r, days, h, 0.05))),
  "    \\midrule", sweep_row(4000, ret, FORECASTS[["HS h=4000"]][, match(0.05, ALPHAS)]))

write_table("tab_app_hs_sweep.tex", "Lookback of Historical Simulation at the 95\\% portfolio Value-at-Risk", "tab:app-hs-sweep",
  list(tabular("r rrr r l", row("$h$", "Viol. (\\%)", "$p_{\\mathrm{UC}}$", "$p_{\\mathrm{CC}}$", "Loss", "Result"), body)),
  "Forecasts cover 1993--2025 (8,024 dates) for lookbacks up to $h=2{,}000$ and 2001--2025 (6,023 dates) for $h=4{,}000$. Viol. is the violation rate and Loss the mean tick loss ($\\times 10^{-4}$). $p_{\\mathrm{UC}}$ and $p_{\\mathrm{CC}}$ are unconditional and conditional coverage $p$-values, and a lookback passes when both exceed 0.05.")
cat("Section 5.7: Tables 9, 10 and G1 written\n")
