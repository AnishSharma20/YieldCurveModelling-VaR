# Calculate portfolio VaR and capital charges (Section 4.6)

# Calculate bond returns from log yield changes or changes in percentage points
bond_return_log <- function(y_pct, x, months) -(months / 12) * (y_pct / 100) * (exp(x) - 1)
bond_return_diff <- function(dy_pct, months) -(months / 12) * dy_pct / 100

# For combined forecasts, average the models' yield quantiles first (bottom-up)
# Convert upper yield quantiles to lower bond return quantiles
# Average the results across the five bonds
bottom_up_log <- function(q) sapply(PORT$alphas, function(a) { ti <- level(1 - a)
  rowMeans(sapply(seq_along(MONTHS), function(j) bond_return_log(LOG$yield_at_origin[, j], q[, ti, j], MONTHS[j]))) })

bottom_up_diff <- function(q) sapply(PORT$alphas, function(a) { ti <- level(1 - a)
  rowMeans(sapply(seq_along(MONTHS), function(j) bond_return_diff(q[, ti, j], MONTHS[j]))) })

# Estimate each day's return quantile using the previous h days
historical_simulation <- function(r, days, h, alpha) vapply(days, function(t) {
  x <- r[(t - h):(t - 1)]; unname(quantile(x[!is.na(x)], alpha)) }, 0)

# Returns the daily portfolio quantiles for Table 9
# Reverse the sign of each quantile to get VaR
portfolio_forecasts <- function() {
  days <- match(PORT$dates, PORT$history$date); stopifnot(!anyNA(days))
  hs <- function(h) sapply(PORT$alphas, function(a) historical_simulation(PORT$history$return, days, h, a))

  list(`HS h=250` = hs(250), `HS h=4000` = hs(4000),
    `Bottom-up log EWMA98` = bottom_up_log(LOG$q$EWMA98), `Bottom-up log COMB-ALL` = bottom_up_log(LOG$q[["COMB-ALL"]]),
    `Bottom-up diff EWMA98` = bottom_up_diff(BP$q$EWMA98), `Bottom-up diff COMB-ALL` = bottom_up_diff(BP$q[["COMB-ALL"]]),
    `Direct log EWMA98` = PORT$direct_log$EWMA98, `Direct log COMB-ALL` = Reduce(`+`, PORT$direct_log[COMB_ALL_MEMBERS]) / 5,
    `Direct diff EWMA98` = PORT$direct_diff$EWMA98, `Direct diff COMB-ALL` = Reduce(`+`, PORT$direct_diff[COMB_ALL_MEMBERS]) / 5)
}

# Basel daily capital charge uses the higher of yesterday's 99% VaR and the 60-day average times a multiplier
# Set the multiplier using the number of violations in the past 250 days
capital_charge <- function(v, ret_pct) {
  k_of <- function(n) ifelse(n <= 4, 0, ifelse(n == 5, 0.40, ifelse(n == 6, 0.50, ifelse(n == 7, 0.65, ifelse(n == 8, 0.75, ifelse(n == 9, 0.85, 1))))))

  hit <- as.integer(ret_pct < -v); days <- 251:length(v)
  n_viol <- vapply(days, function(t) sum(hit[(t - 250L):(t - 1L)]), 0)
  charge <- vapply(seq_along(days), function(i) { t <- days[i]; max(v[t - 1L], (3 + k_of(n_viol[i])) * mean(v[(t - 60L):(t - 1L)])) }, 0)
  list(charge = mean(charge), green = 100 * mean(n_viol <= 4), yellow = 100 * mean(n_viol >= 5 & n_viol <= 9), red = 100 * mean(n_viol >= 10))
}
