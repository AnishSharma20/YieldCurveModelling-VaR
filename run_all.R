# Build all 33 tables from stored forecasts and compare them with the paper
# Run: Rscript run_all.R

Sys.setenv(VAR_ROOT = normalizePath("."))

scripts <- c(
  "analysis/s5_1_replication.R",        # Table 1, A1-A5
  "analysis/s5_2_volatility_models.R",  # Table 2, B1, B2
  "analysis/s5_3_correlations.R",       # Table 3, C1-C4
  "analysis/s5_4_combination.R",        # Tables 4-6, D1-D4
  "analysis/s5_5_components.R",         # Table 7, E1
  "analysis/s5_6_caviar.R",             # Table 8, F1-F3
  "analysis/s5_7_portfolio.R",          # Tables 9, 10, G1
  "analysis/app_h_i.R")                 # H1, I1, I2

for (s in scripts) {
  t0 <- Sys.time()
  status <- system2("Rscript", s)
  if (status != 0) stop(s, " failed")
  cat(sprintf("  (%s, %.0f s)\n", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

status <- system2("Rscript", "check/compare.R")
if (status != 0) stop("the tables differ from the paper (check/comparison.csv)")
