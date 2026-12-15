# The forecasting model (Sections 3 and 4.1-4.6).
# Use rows t+1 to t+4000 to forecast row t+4001

W <- 4000L                                   # rolling window (days)
TAU_GRID <- c(0.01, 0.025, 0.05, seq(0.10, 0.90, 0.05), 0.95, 0.975, 0.99)
KEY_MONTHS <- c(3L, 12L, 60L, 120L, 360L)    # 3M, 1Y, 5Y, 10Y, 30Y
GARCH_SEED <- 42L

# ---- Data (Section 3.2)
# Use the previous day's curve for 22 Nov 2005 due to a suspected data error
# For log changes only, replace non-positive yields with the last positive yield
clean_yields <- function(Y, dates, carry_forward = TRUE) {
  k <- which(dates == as.Date("2005-11-22")); if (length(k)) Y[k, ] <- Y[k - 1, ]

  if (carry_forward) {
    bad <- which(Y <= 0, arr.ind = TRUE)
    for (i in seq_len(nrow(bad))) Y[bad[i, 1], bad[i, 2]] <- Y[bad[i, 1] - 1, bad[i, 2]]
  }
  Y
}

yield_changes <- function(Y, type = c("log", "diff")) {
  type <- match.arg(type)
  if (type == "log") apply(log(Y), 2, diff) else apply(Y, 2, diff)
}

# ---- Rolling PCA (Section 4.1)
# Flip each PC if its loadings sum to a negative value
pca_signs <- function(rotation) ifelse(colSums(rotation) < 0, -1, 1)

# Keep the first k PCs of standardised yield changes
pca_scores <- function(X_window, k = 3L) {
  fit <- prcomp(X_window, center = TRUE, scale. = TRUE, rank. = k)
  sweep(fit$x, 2, pca_signs(fit$rotation), `*`)
}

# ---- EWMA factor volatility (Sections 4.1 and 4.3)
# Start with the sample covariance and include each day's shock in its update
ewma_cov_path <- function(scores, i, j, lambda) {
  m <- colMeans(scores)
  input <- c(stats::cov(scores)[i, j], (1 - lambda) * ((scores[, i] - m[i]) * (scores[, j] - m[j]))[-1])
  as.numeric(stats::filter(input, filter = lambda, method = "recursive"))
}

ewma_variances <- function(scores, lambda) sapply(seq_len(ncol(scores)), function(i) ewma_cov_path(scores, i, i, lambda))
# Compute the three pairwise EWMA correlations
ewma_correlations <- function(scores, lambda) {
  v <- ewma_variances(scores, lambda)
  cbind(ewma_cov_path(scores, 1, 2, lambda) / sqrt(v[, 1] * v[, 2]), ewma_cov_path(scores, 1, 3, lambda) / sqrt(v[, 1] * v[, 3]),
    ewma_cov_path(scores, 2, 3, lambda) / sqrt(v[, 2] * v[, 3]))
}

# ---- GARCH factor volatility (Section 4.2)
# Each model returns the conditional variances of the scores
# Univariate models (zero mean, Normal innovations) are fitted to each score separately
# The last row gives the next day's variances
univariate_garch <- function(type, scores) {
  spec <- rugarch::ugarchspec(variance.model = list(model = type, garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = FALSE), distribution.model = "norm")

  H <- matrix(NA_real_, nrow(scores) + 1L, ncol(scores))
  for (i in seq_len(ncol(scores))) {
    fit <- rugarch::ugarchfit(spec, scores[, i], solver = "hybrid")
    if (!identical(as.numeric(rugarch::convergence(fit)), 0)) return(NULL)
    H[, i] <- c(as.numeric(rugarch::sigma(fit)), as.numeric(rugarch::sigma(rugarch::ugarchforecast(fit, n.ahead = 1))))^2
  }
  H
}

diag3 <- function(H) cbind(H[1, 1, ], H[2, 2, ], H[3, 3, ])

# DCC-GARCH: GARCH(1,1) margins and a DCC(1,1) correlation, Normal
dcc_garch <- function(scores) {
  margin <- rugarch::ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = FALSE), distribution.model = "norm")
  spec <- rmgarch::dccspec(uspec = rugarch::multispec(replicate(3, margin)), dccOrder = c(1, 1), distribution = "mvnorm")

  fit <- rmgarch::dccfit(spec, data = scores, fit.control = list(eval.se = FALSE))
  if (!identical(as.numeric(fit@mfit$convergence), 0)) return(NULL)
  rbind(diag3(rmgarch::rcov(fit)), diag(rmgarch::rcov(rmgarch::dccforecast(fit, n.ahead = 1))[[1]][, , 1]))
}

# GO-GARCH: GARCH(1,1) on independent components (fastica), Normal
go_garch <- function(scores) {
  spec <- rmgarch::gogarchspec(mean.model = list(model = "constant"), variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    distribution.model = "mvnorm", ica = "fastica")
  fit <- rmgarch::gogarchfit(spec, data = scores)
  rbind(diag3(rmgarch::rcov(fit)), diag(rmgarch::rcov(rmgarch::gogarchforecast(fit, n.ahead = 1))[[1]][, , 1]))
}

# Use one BEKK(1,1) step to forecast tomorrow's variances
bekk <- function(scores) {
  fit <- BEKKs::bekk_fit(BEKKs::bekk_spec(model = list(type = "bekk", asymmetric = FALSE)), scores)
  if (!isTRUE(fit$BEKK_valid)) return(NULL)

  step <- function(H, r) { r <- matrix(r, nrow = 1); fit$C0 %*% t(fit$C0) + t(fit$A) %*% t(r) %*% r %*% fit$A + t(fit$G) %*% H %*% fit$G }
  n <- nrow(scores); H_n <- matrix(fit$H_t[n, ], 3, 3)
  rbind(fit$H_t[, c(1, 5, 9)], diag(step(H_n, scores[n, ])))
}

# ---- Model regressors
# Build end-of-day variances and optional correlations
# Retry failed GARCH fits up to three times with new seeds
SPECIFICATIONS <- list(
  "EWMA98" = list(type = "ewma", lambda = 0.98), "EWMA94" = list(type = "ewma", lambda = 0.94),
  "EWMA98-C" = list(type = "ewma", lambda = 0.98, correlations = TRUE), "EWMA94-C" = list(type = "ewma", lambda = 0.94, correlations = TRUE),
  "EWMA98-6" = list(type = "ewma", lambda = 0.98, components = 6L),

  "GJR-GARCH" = list(type = "garch", fit = function(s) univariate_garch("gjrGARCH", s)),
  "EGARCH" = list(type = "garch", fit = function(s) univariate_garch("eGARCH", s)),
  "Component GARCH" = list(type = "garch", fit = function(s) univariate_garch("csGARCH", s)),
  "DCC-GARCH" = list(type = "garch", fit = dcc_garch), "GO-GARCH" = list(type = "garch", fit = go_garch),
  "BEKK" = list(type = "garch", fit = bekk))

factor_regressors <- function(spec, scores) {
  if (spec$type == "ewma") return(list(V = ewma_variances(scores, spec$lambda), R = if (isTRUE(spec$correlations)) ewma_correlations(scores, spec$lambda)))

  for (k in 0:3) {
    set.seed(GARCH_SEED + k)
    H <- tryCatch(spec$fit(scores), error = function(e) NULL)
    if (!is.null(H) && nrow(H) == nrow(scores) + 1L && all(is.finite(H)) && all(H > 0)) return(list(V = H[-1, , drop = FALSE], R = NULL))
  }
  NULL
}

# ---- Quantile regression (Sections 4.1 and 4.6)
# Lagged fits pair today's change with yesterday's regressors
# Both timings use the final day's regressors for the forecast
fit_quantiles <- function(X, y, taus, lagged = TRUE) {
  n <- nrow(X); rows_y <- if (lagged) 2:n else 1:n; rows_x <- if (lagged) 1:(n - 1) else 1:n
  sapply(taus, function(tau) { b <- quantreg::rq.fit.br(X[rows_x, , drop = FALSE], y[rows_y], tau = tau)$coefficients; sum(X[n, ] * b) })
}

# Forecast one day's quantiles by maturity or directly for the portfolio
forecast_day <- function(X, t, spec_name, key_cols, taus = TAU_GRID, scale = "stdev", lagged = TRUE, portfolio = NULL) {
  spec <- SPECIFICATIONS[[spec_name]]; window <- (t + 1):(t + W)
  scores <- pca_scores(X[window, ], if (is.null(spec$components)) 3L else spec$components)
  reg <- factor_regressors(spec, scores); if (is.null(reg)) return(NULL)

  Xr <- cbind(1, if (scale == "stdev") sqrt(reg$V) else reg$V, reg$R)
  if (!is.null(portfolio)) return(fit_quantiles(Xr, portfolio[window], taus, lagged))
  sapply(key_cols, function(col) fit_quantiles(Xr, X[window, col], taus, lagged))
}

# ---- CAViaR (Section 4.5)
# Fit SAV or AS by minimising tick loss for each maturity and quantile
# Initialise with the sample quantile of the first 300 days and reuse prior fits
# On day one and every 250 days thereafter, refine the best 5 of 2,000 starts
caviar_path <- function(b, y, spec, q0) {
  u <- if (spec == "SAV") b[1] + b[3] * abs(y) else b[1] + b[3] * pmax(y, 0) + b[4] * pmax(-y, 0)
  c(q0, as.numeric(stats::filter(u, b[2], method = "recursive", init = q0)))
}

caviar_objective <- function(b, y, spec, q0, tau) {
  if (!all(is.finite(b)) || abs(b[2]) >= 1) return(1e10)
  e <- y - caviar_path(b, y, spec, q0)[seq_along(y)]; v <- sum(e * (tau - (e < 0))); if (is.finite(v)) v else 1e10
}

caviar_refine <- function(b, y, spec, q0, tau) {
  f <- function(p) caviar_objective(p, y, spec, q0, tau)
  o1 <- optim(b, f, method = "Nelder-Mead", control = list(maxit = 3000, reltol = 1e-12))
  o2 <- optim(o1$par, f, method = "Nelder-Mead", control = list(maxit = 3000, reltol = 1e-12))
  if (o2$value <= o1$value) o2 else o1
}

caviar_random_starts <- function(y, spec, qemp, n = 2000L) {
  b2 <- runif(n, 0.5, 0.999); b3 <- runif(n, -0.5, 0.5)
  if (spec == "SAV") return(cbind((1 - b2) * qemp - b3 * mean(abs(y)), b2, b3))
  b4 <- runif(n, -0.5, 0.5); cbind((1 - b2) * qemp - b3 * mean(pmax(y, 0)) - b4 * mean(pmax(-y, 0)), b2, b3, b4)
}

# x: the changes of one maturity; rows: the row of each forecast day in x
caviar_forecasts <- function(x, rows, spec, tau, seed) {
  set.seed(seed); prev <- NULL; q <- rep(NA_real_, length(rows))
  for (d in seq_along(rows)) {
    y <- x[(rows[d] - W):(rows[d] - 1)]; q0 <- unname(quantile(y[1:300], tau)); qemp <- unname(quantile(y, tau))
    starts <- list()

    if (is.null(prev) || (d - 1L) %% 250L == 0L) {
      R <- caviar_random_starts(y, spec, qemp); v <- apply(R, 1, caviar_objective, y = y, spec = spec, q0 = q0, tau = tau)
      starts <- lapply(order(v)[1:5], function(i) R[i, ])
    }

    if (!is.null(prev)) starts <- c(starts, list(prev))
    fits <- Filter(function(o) !is.null(o) && is.finite(o$value) && o$value < 1e10,
      lapply(starts, function(b) tryCatch(caviar_refine(b, y, spec, q0, tau), error = function(e) NULL)))
    best <- if (length(fits)) fits[[which.min(vapply(fits, `[[`, 0, "value"))]] else list(par = prev)
    prev <- best$par; q[d] <- caviar_path(best$par, y, spec, q0)[W + 1L]
  }
  q
}
