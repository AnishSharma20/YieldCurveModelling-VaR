# Check how stable the rolling PCA loadings are from one forecast day to the next (Section 4.1.1)
# Run: Rscript check/loading_stability.R  (about 4 minutes)

suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("VAR_ROOT", ".")
source(file.path(ROOT, "R", "forecasting.R"))
DATES <- readRDS(file.path(ROOT, "data", "forecasts_log", "_common.rds"))$dates

# Use the log-yield changes and windows of the stored forecasts
yields <- readRDS(file.path(ROOT, "data", "yields.rds"))
X <- yield_changes(clean_yields(yields$yields, yields$dates, TRUE), "log")
stopifnot(identical(yields$dates[-1][W + seq_along(DATES) + 1L], DATES))
n <- length(DATES)
K <- 7L                                      # PCs checked; keep one more so a swap of PC7 with PC8 shows

# ---- Rolling PCA (Section 4.1)
# Day t uses rows t+1 to t+4000, as in forecast_day()
# The eigenvectors of the correlation matrix are the loadings of prcomp(scale. = TRUE)
# Update the window sums one row at a time
# Recompute them every 500 days so rounding errors cannot build up
window_sums <- function(t) { S <- X[(t + 1):(t + W), ]; list(s1 = colSums(S), s2 = crossprod(S)) }

window_pca <- function(s) {
  m <- s$s1 / W; C <- (s$s2 - W * tcrossprod(m)) / (W - 1); e <- eigen(C / tcrossprod(sqrt(diag(C))), symmetric = TRUE)
  V <- e$vectors[, 1:(K + 1)]
  list(V = sweep(V, 2, pca_signs(V), `*`), lambda = e$values[1:(K + 1)])
}

# Compare each day's loadings with the previous day's
# cos: inner product of the same PC on both days, negative for a sign flip
# best: the previous day's PC (of K + 1) closest to today's, different from k for a rank swap
CHECK_DAYS <- c(1L, 500L, 501L, 3000L, n)

cosk <- matrix(NA_real_, n, K); best <- matrix(NA_integer_, n, K)
lambda <- loadsum <- matrix(NA_real_, n, K + 1)
kept <- list(); prev <- NULL; s <- window_sums(1L)

for (t in seq_len(n)) {
  if (t > 1 && (t - 1L) %% 500L == 0L) s <- window_sums(t)
  else if (t > 1) {
    s$s1 <- s$s1 + X[t + W, ] - X[t, ]
    s$s2 <- s$s2 + tcrossprod(X[t + W, ]) - tcrossprod(X[t, ])
  }

  p <- window_pca(s); V <- p$V
  lambda[t, ] <- p$lambda; loadsum[t, ] <- colSums(V)
  if (!is.null(prev)) {
    M <- crossprod(prev, V[, 1:K])           # rows: previous day's PCs, columns: today's
    cosk[t, ] <- diag(M); best[t, ] <- apply(abs(M), 2, which.max)
  }

  if (t %in% CHECK_DAYS) kept[[as.character(t)]] <- p
  prev <- V
}

# ---- Summary
pairs <- 2:n
pcs <- rbindlist(lapply(seq_len(K), function(k) {
  a <- abs(cosk[pairs, k])
  data.table(component = paste0("PC", k), min_abs_cos = min(a), date_of_min = DATES[pairs][which.min(a)],
    sign_flips = sum(cosk[pairs, k] < 0), rank_swaps = sum(best[pairs, k] != k))
}))

r34 <- lambda[, 3] / lambda[, 4]; r67 <- lambda[, 6] / lambda[, 7]; share <- rowSums(lambda[, 1:3]) / ncol(X)

# ---- Check against the forecasting code's PCA
# prcomp(scale. = TRUE) with pca_signs() gives the same loadings and eigenvalues on fixed days
# and the same cos and best on the days of each minimum
# Pass if the largest absolute difference is below 1e-8
prcomp_pca <- function(t) {
  fit <- prcomp(X[(t + 1):(t + W), ], center = TRUE, scale. = TRUE, rank. = K + 1)
  list(V = sweep(fit$rotation, 2, pca_signs(fit$rotation), `*`), lambda = fit$sdev[1:(K + 1)]^2)
}

res <- list()
check <- function(what, d) {
  res[[length(res) + 1]] <<- data.table(check = what, max_abs_difference = d, ok = d < 1e-8)
  cat(sprintf("%-50s %.2e %s\n", what, d, if (d < 1e-8) "OK" else "DIFFERENT"))
}

for (t in CHECK_DAYS) {
  q <- prcomp_pca(t)
  check(sprintf("Loadings, day %d", t), max(abs(kept[[as.character(t)]]$V - unname(q$V))))
  check(sprintf("Eigenvalues, day %d", t), max(abs(kept[[as.character(t)]]$lambda - q$lambda)))
}

for (t in sort(unique(match(pcs$date_of_min, DATES)))) {
  M <- crossprod(prcomp_pca(t - 1L)$V, prcomp_pca(t)$V[, 1:K])
  check(sprintf("cos, %s", DATES[t]), max(abs(diag(M) - cosk[t, ])))
  check(sprintf("best, %s", DATES[t]), max(abs(apply(abs(M), 2, which.max) - best[t, ])))
}

checks <- rbindlist(res)
cat(sum(checks$ok), "of", nrow(checks), "checks reproduce prcomp\n")

# ---- Output
out <- data.table(date = DATES, cosk, best, lambda, loadsum)
setnames(out, c("date", paste0("cos_", 1:K), paste0("best_", 1:K), paste0("lambda_", 1:(K + 1)), paste0("loadsum_", 1:(K + 1))))
fwrite(out, file.path(ROOT, "check", "loading_stability.csv"))
fwrite(pcs, file.path(ROOT, "check", "loading_stability_summary.csv"))

cat("\n", length(pairs), " pairs of consecutive forecast days\n", sep = "")
print(pcs[, .(component, min_abs_cos = sprintf("%.6f", min_abs_cos), date_of_min, sign_flips, rank_swaps)])
cat(sprintf("min lambda3/lambda4 = %.4f (%s)\n", min(r34), DATES[which.min(r34)]))
cat(sprintf("min lambda6/lambda7 = %.4f (%s)\n", min(r67), DATES[which.min(r67)]))
cat(sprintf("the first three PCs explain %.2f%% to %.2f%% of the variance\n", 100 * min(share), 100 * max(share)))

# The thesis relies on these four results
claims <- data.table(claim = c("None of PC1-PC6 changes rank", "None of PC1-PC3 changes sign",
  "min |cos| is at least 0.99 for PC1-PC3", "lambda3/lambda4 is at least 1.39 on every day"),
  ok = c(all(pcs$rank_swaps[1:6] == 0), all(pcs$sign_flips[1:3] == 0), all(pcs$min_abs_cos[1:3] >= 0.99), min(r34) >= 1.39))
print(claims)

if (!all(checks$ok)) stop("the rolling PCA does not reproduce prcomp")
if (!all(claims$ok)) stop("the loadings do not support the thesis")
