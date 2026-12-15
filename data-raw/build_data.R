# Copy the original forecast results into data/
# Run from its root: Rscript build_data.R <this repo>/data <caviar_q.rds>
# with PRW_DATE_TAG=2025 PRW_SMOOTH_2005=on PRW_NONPOS=carryfwd.

args <- commandArgs(trailingOnly = TRUE)
OUT <- args[1]
CAVIAR <- args[2]
source("evaluation/volmodels/R/setup.R")
suppressPackageStartupMessages({ library(data.table); library(parallel) })
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# A set of forecasts is a folder: _common.rds (dates, levels, maturities,
# realised changes) and one file per specification [day, level, maturity].
save_forecasts <- function(common, q, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(common, file.path(dir, "_common.rds"), compress = "xz")
  for (m in names(q)) saveRDS(q[[m]], file.path(dir, paste0(m, ".rds")), compress = "xz")
}

# One stored forecast: the 23 files (one per level) of a pipeline model.
read_model <- function(name, scale = "stdev", column = "qLogChg") {
  q <- array(NA_real_, c(length(dates), length(taus), length(key_mats)))

  for (ti in seq_along(taus)) {
    f <- prw_vm_betas_path(V2025$root, variant, V2025$drtag, w, name, 1 - taus[ti], scale, create = FALSE)
    d <- fread(f, select = c("Date", sprintf("M%d_%s", key_mats, column)))
    stopifnot(all(as.Date(as.character(d$Date)) == dates))
    for (j in seq_along(key_mats)) q[, ti, j] <- d[[1 + j]]
  }
  q
}

# ---- Maturity forecasts, log-yield changes
LOG_MODELS <- list(
  # Use the previous day's standard deviations in Sections 5.2-5.6
  "EWMA98" = c("EWMA98-lag", "stdev"),
  "EWMA94" = c("EWMA94-lag", "stdev"),
  "GJR-GARCH" = c("gjrGARCH-N-lag", "stdev"),
  "EGARCH" = c("eGARCH-N-lag", "stdev"),
  "Component GARCH" = c("csGARCH-N-lag", "stdev"),
  "BEKK" = c("BEKK-N-lag", "stdev"),
  "DCC-GARCH" = c("DCC-N-lag", "stdev"),
  "GO-GARCH" = c("GOGARCH-N-lag", "stdev"),
  "EWMA98-C" = c("EWMA98-C-lag", "stdev"),
  "EWMA94-C" = c("EWMA94-C-lag", "stdev"),
  "EWMA98-6" = c("EWMA98-PC6-lag", "stdev"),

  # Vary the timing and scale of EWMA98 in Section 5.1
  "EWMA98 contemporaneous" = c("EWMA98", "stdev"),
  "EWMA98-var contemporaneous" = c("EWMA98", "variance"),
  "EWMA98-var lagged" = c("EWMA98-lag", "variance"))

Q <- lapply(LOG_MODELS, function(x) read_model(x[1], x[2]))
stopifnot(max(abs(Q$EWMA98 - FC[["EWMA98-lag"]])) < 1e-12, max(abs(Q[["GO-GARCH"]] - FC[["GO-GARCH-N-lag"]])) < 1e-12,
  max(abs(Q[["EWMA98-var contemporaneous"]] - FC[["EWMA98-var"]])) < 1e-12)

cv <- readRDS(CAVIAR)
stopifnot(identical(cv$dates, dates), isTRUE(all.equal(cv$taus, taus)))
Q[["CAViaR-SAV"]] <- cv$q[["CAViaR-SAV"]]
Q[["CAViaR-AS"]] <- cv$q[["CAViaR-AS"]]

missing_days <- vapply(Q, function(q) sum(apply(is.na(q), 1, any)), 0L)
print(missing_days[missing_days > 0])

lv <- load_levels()
save_forecasts(list(dates = dates, taus = taus, maturities = unname(MAT_LAB), months = key_mats, actual = act,
  yield_at_origin = unname(lv$y_o)), Q, file.path(OUT, "forecasts_log"))

# ---- Maturity forecasts, simple yield differences (percentage points)
BP_MODELS <- c("EWMA98" = "EWMA98-lag-sd", "EWMA94" = "EWMA94-lag-sd", "GO-GARCH" = "GOGARCH-N-lag-sd",
  "EWMA98-C" = "EWMA98-C-lag-sd", "EWMA94-C" = "EWMA94-C-lag-sd")
QB <- lapply(BP_MODELS, read_model, column = "qDiff")

f <- prw_vm_betas_path(V2025$root, variant, V2025$drtag, w, "EWMA98-lag-sd", 0.5, "stdev", create = FALSE)
act_diff <- as.matrix(fread(f, select = sprintf("M%d_Actual", key_mats)))
dimnames(act_diff) <- NULL
stopifnot(max(abs(act_diff - (lv$act_bp / 100))) < 1e-12)

save_forecasts(list(dates = dates, taus = taus, maturities = unname(MAT_LAB), months = key_mats, actual = act_diff),
  QB, file.path(OUT, "forecasts_bp"))

# ---- Portfolio
ALPHAS <- c(0.01, 0.025, 0.05)
canon <- read_canonical_returns("PRWport", "-sm2005")
ret <- canon$Return[canonical_index(dates, canon)]

read_direct <- function(name) sapply(ALPHAS, function(a) {
  d <- fread(prw_vm_betas_path(V2025$root, variant, V2025$drtag, w, name, 1 - a, "stdev", create = FALSE), select = c("Date", "MPort_qRet"))
  stopifnot(all(as.Date(as.character(d$Date)) == dates)); d$MPort_qRet })

MEMBERS <- c("EWMA98" = "EWMA98", "EWMA94" = "EWMA94", "GO-GARCH" = "GOGARCH-N", "EWMA98-C" = "EWMA98-C", "EWMA94-C" = "EWMA94-C")
direct_log <- lapply(MEMBERS, function(m) read_direct(paste0(m, "-lag-direct")))
direct_diff <- lapply(MEMBERS, function(m) read_direct(paste0(m, "-lag-direct-sd")))
saveRDS(list(dates = dates, alphas = ALPHAS, return = ret, history = data.frame(date = as.Date(canon$Date), return = canon$Return),
  direct_log = direct_log, direct_diff = direct_diff), file.path(OUT, "portfolio.rds"), compress = "xz")

# ---- Coefficients on the correlations (Table C2, Panel C)
STAB_TAUS <- c(0.01, 0.05, 0.50, 0.95, 0.99)
coefs <- lapply(c("EWMA98-C" = "EWMA98-C-lag", "EWMA94-C" = "EWMA94-C-lag"), function(m) {
  a <- array(NA_real_, c(length(dates), length(STAB_TAUS), length(key_mats), 3))

  for (k in seq_along(STAB_TAUS)) {
    d <- fread(prw_vm_betas_path(V2025$root, variant, V2025$drtag, w, m, 1 - STAB_TAUS[k], "stdev", create = FALSE))
    stopifnot(all(as.Date(as.character(d$Date)) == dates))
    for (j in seq_along(key_mats)) for (g in 1:3) a[, k, j, g] <- d[[sprintf("M%d_%s_Beta", key_mats[j], c("Corr12", "Corr13", "Corr23")[g])]]
  }
  a })

saveRDS(list(dates = dates, taus = STAB_TAUS, maturities = unname(MAT_LAB), pairs = c("12", "13", "23"), coef = coefs),
  file.path(OUT, "corr_coefficients.rds"), compress = "xz")

# ---- Factor correlations at every forecast origin (Table C2, Panel D)
# Take the EWMA correlations from the last day of each PCA window
ewma_cov_last <- function(s, i, j, lam) {
  m <- colMeans(s); di <- s[, i] - m[i]; dj <- s[, j] - m[j]
  H <- as.numeric(stats::filter(c(stats::cov(s)[i, j], ((1 - lam) * di * dj)[-1]), filter = lam, method = "recursive"))
  H[length(H)]
}

ewma_corr_last <- function(s, lam) {
  v <- sapply(1:3, function(i) ewma_cov_last(s, i, i, lam))
  c(ewma_cov_last(s, 1, 2, lam) / sqrt(v[1] * v[2]), ewma_cov_last(s, 1, 3, lam) / sqrt(v[1] * v[3]), ewma_cov_last(s, 2, 3, lam) / sqrt(v[2] * v[3]))
}

log_changes <- apply(log(lv$Ymat), 2, diff)
rho <- do.call(rbind, mclapply(seq_along(dates), function(t) { s <- pca_window(t, log_changes)$scores
  c(ewma_corr_last(s, 0.98), ewma_corr_last(s, 0.94)) }, mc.cores = max(1L, detectCores() - 1L)))
colnames(rho) <- c("rho12_98", "rho13_98", "rho23_98", "rho12_94", "rho13_94", "rho23_94")
saveRDS(list(dates = dates, rho = rho), file.path(OUT, "factor_correlations.rds"), compress = "xz")

# ---- Published results of Pimentel et al. (2022)
t2 <- fread("evaluation/tables/selected-csv/table2-paper.csv"); t3 <- fread("evaluation/tables/selected-csv/table3-paper.csv")
lev <- c(1, 2.5, 5, seq(10, 90, 5), 95, 97.5, 99)
hit <- as.matrix(t2[, paste0("hit_", lev), with = FALSE]); dimnames(hit) <- list(t2$maturity, lev)
uc <- as.matrix(t3[, paste0("UC_", lev), with = FALSE]); cc <- as.matrix(t3[, paste0("CC_", lev), with = FALSE])
dimnames(uc) <- dimnames(cc) <- list(t3$maturity, lev)
saveRDS(list(levels = lev, hit_rate = hit, p_uc = uc, p_cc = cc), file.path(OUT, "prw_published.rds"))

# Save the raw yields so we can recalculate and check the forecasts
yd <- read_lw_yields(dataset_daily_yields_csv(), as.Date("1985-11-25"), as.Date("2025-12-31"))$data
Y <- as.matrix(yd[, paste0(1:360, " M")]); dimnames(Y) <- list(NULL, paste0(1:360, " M"))
saveRDS(list(dates = as.Date(yd$Date), yields = Y,
  source = "Liu and Wu (2021), Reconstructing the Yield Curve, JFE 142(3); daily zero-coupon yields, full precision file LW_daily_fp.csv"),
  file.path(OUT, "yields.rds"), compress = "xz")

cat("data written to", OUT, "\n")
