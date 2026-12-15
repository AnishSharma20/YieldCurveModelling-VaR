# Recalculate selected forecasts and compare them with the saved values
# Run: Rscript check/verify_forecasting.R  (about 20 minutes)

suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("VAR_ROOT", ".")
source(file.path(ROOT, "R", "forecasting.R"))

read_forecasts <- function(dir) {
  x <- readRDS(file.path(dir, "_common.rds"))
  files <- setdiff(list.files(dir, pattern = "\\.rds$"), "_common.rds")
  x$q <- lapply(setNames(file.path(dir, files), sub("\\.rds$", "", files)), readRDS)
  x
}

LOG <- read_forecasts(file.path(ROOT, "data", "forecasts_log"))
BP <- read_forecasts(file.path(ROOT, "data", "forecasts_bp"))
PORT <- readRDS(file.path(ROOT, "data", "portfolio.rds"))

# Load daily yields in percent from Liu and Wu (2021)
yields <- readRDS(file.path(ROOT, "data", "yields.rds"))
dates_y <- yields$dates; Y <- yields$yields

X_log <- yield_changes(clean_yields(Y, dates_y, TRUE), "log")
X_diff <- yield_changes(clean_yields(Y, dates_y, FALSE), "diff")
xdates <- dates_y[-1]; key_cols <- paste0(KEY_MONTHS, " M")
stopifnot(identical(xdates[W + seq_along(LOG$dates) + 1L], LOG$dates))
stopifnot(max(abs(X_log[W + seq_along(LOG$dates) + 1L, key_cols] - LOG$actual)) < 1e-12)

DAYS <- c(1L, 3000L, 6023L)
res <- list()
# Pass if the largest absolute difference is below 1e-6
# For GARCH and CAViaR, also pass if it is below 0.1% of the largest absolute forecast
NUMERICAL <- c("GJR-GARCH", "EGARCH", "Component GARCH", "DCC-GARCH", "GO-GARCH", "BEKK", "CAViaR")

check <- function(what, ours, stored) {
  d <- max(abs(ours - stored)); rel <- d / max(abs(stored))
  numerical <- any(startsWith(what, NUMERICAL)); ok <- d < 1e-6 || (numerical && rel < 1e-3)
  res[[length(res) + 1]] <<- data.table(check = what, max_abs_difference = d, relative_difference = rel, ok = ok)
  cat(sprintf("%-55s %.2e %.2e %s\n", what, d, rel, if (ok) "OK" else "DIFFERENT"))
}

for (s in names(SPECIFICATIONS)) for (t in DAYS) check(sprintf("%s, day %d, log changes", s, t), forecast_day(X_log, t, s, key_cols), LOG$q[[s]][t, , ])

for (t in DAYS) {
  check(sprintf("EWMA98 contemporaneous, day %d", t), forecast_day(X_log, t, "EWMA98", key_cols, lagged = FALSE), LOG$q[["EWMA98 contemporaneous"]][t, , ])
  check(sprintf("EWMA98 variance, contemporaneous, day %d", t), forecast_day(X_log, t, "EWMA98", key_cols, scale = "variance", lagged = FALSE), LOG$q[["EWMA98-var contemporaneous"]][t, , ])
  check(sprintf("EWMA98 variance, lagged, day %d", t), forecast_day(X_log, t, "EWMA98", key_cols, scale = "variance"), LOG$q[["EWMA98-var lagged"]][t, , ])
  for (s in c("EWMA98", "EWMA94-C")) check(sprintf("%s, day %d, simple differences", s, t), forecast_day(X_diff, t, s, key_cols), BP$q[[s]][t, , ])

  # Check direct EWMA98 forecasts for portfolio returns at 1%, 2.5% and 5%
  port <- rep(NA_real_, nrow(X_diff)); port[match(PORT$history$date, xdates, nomatch = 0)] <- PORT$history$return[PORT$history$date %in% xdates]
  check(sprintf("Direct EWMA98, day %d, simple differences", t), forecast_day(X_diff, t, "EWMA98", key_cols, taus = PORT$alphas, portfolio = port), PORT$direct_diff$EWMA98[t, ])
}

# Check two 3M CAViaR forecasts on the first day using the same seeds as on IDUN
rows <- W + seq_along(LOG$dates) + 1L
for (task in list(list(spec = "SAV", j = 1, ti = 3), list(spec = "AS", j = 1, ti = 21))) {
  k <- task$ti + 23L * (task$j - 1L) + if (task$spec == "AS") 115L else 0L
  q <- caviar_forecasts(X_log[, key_cols[task$j]], rows[1], task$spec, TAU_GRID[task$ti], 20261204L + k)
  check(sprintf("CAViaR-%s, 3M, tau %.3f, day 1", task$spec, TAU_GRID[task$ti]), q, LOG$q[[paste0("CAViaR-", task$spec)]][1, task$ti, task$j])
}

out <- rbindlist(res); fwrite(out, file.path(ROOT, "check", "verify_forecasting.csv"))
cat(sum(out$ok), "of", nrow(out), "checks reproduce the stored forecasts\n")
if (!all(out$ok)) stop("the forecasting code does not reproduce the stored forecasts")
