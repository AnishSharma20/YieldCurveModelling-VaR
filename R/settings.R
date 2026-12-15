# Load the data and set the forecast dates and quantile levels

suppressPackageStartupMessages(library(data.table))

ROOT <- Sys.getenv("VAR_ROOT", ".")
DATA_DIR <- file.path(ROOT, "data")
TABLE_DIR <- file.path(ROOT, "output", "tables")
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Read forecasts for log yield changes, simple yield changes and portfolio returns
read_forecasts <- function(dir) {
  x <- readRDS(file.path(dir, "_common.rds"))
  files <- setdiff(list.files(dir, pattern = "\\.rds$"), "_common.rds")
  x$q <- lapply(setNames(file.path(dir, files), sub("\\.rds$", "", files)), readRDS)
  x
}

LOG <- read_forecasts(file.path(DATA_DIR, "forecasts_log"))
BP <- read_forecasts(file.path(DATA_DIR, "forecasts_bp"))
PORT <- readRDS(file.path(DATA_DIR, "portfolio.rds"))

DATES <- LOG$dates                   # the 6,023 forecast days, 5 Dec 2001 - 31 Dec 2025
TAUS <- LOG$taus                     # 23 quantile levels: 1, 2.5, 5, 10, ..., 90, 95, 97.5, 99%
MATURITIES <- LOG$maturities         # 3M, 1Y, 5Y, 10Y, 30Y
MONTHS <- LOG$months                 # 3, 12, 60, 120, 360

# Select three quantiles in each tail for the coverage tests
level <- function(tau) which(abs(TAUS - tau) < 1e-9)
LOWER <- vapply(c(0.01, 0.025, 0.05), level, 0L)
UPPER <- vapply(c(0.95, 0.975, 0.99), level, 0L)
TAILS <- c(LOWER, UPPER)

# Use the full sample and a shorter sample ending on 18 Dec 2019
PERIODS <- list(
  `2001-2025` = seq_along(DATES),
  `2001-2019` = which(DATES <= as.Date("2019-12-18")))
stopifnot(length(PERIODS[["2001-2025"]]) == 6023L, length(PERIODS[["2001-2019"]]) == 4513L)

# Fill gaps with the previous day's forecasts so all models use the same dates
carry_forward <- function(q) {
  for (t in which(apply(is.na(q), 1, any))) q[t, , ] <- q[t - 1, , ]
  q
}
LOG$q <- lapply(LOG$q, carry_forward)

# Average the five models' forecasts at each quantile to get COMB-ALL
COMB_ALL_MEMBERS <- c("EWMA98", "EWMA94", "GO-GARCH", "EWMA98-C", "EWMA94-C")
combine <- function(forecasts, members) Reduce(`+`, forecasts[members]) / length(members)
LOG$q[["COMB-ALL"]] <- combine(LOG$q, COMB_ALL_MEMBERS)
BP$q[["COMB-ALL"]] <- combine(BP$q, COMB_ALL_MEMBERS)
