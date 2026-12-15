# Forecast evaluation and backtesting

# ---- Tick loss
# Tick loss for quantile forecast q at level tau
tick_loss <- function(y, q, tau) (tau - (y < q)) * (y - q)

# Sum daily tick losses across quantiles for each maturity
daily_loss <- function(q, y, levels = seq_along(TAUS)) {
  sapply(seq_len(ncol(y)), function(j)
    rowSums(sapply(levels, function(ti) tick_loss(y[, j], q[, ti, j], TAUS[ti]))))
}

# Relative tick loss by maturity and averaged across maturities
rtl_by_maturity <- function(loss, ref, idx) colSums(loss[idx, , drop = FALSE]) / colSums(ref[idx, , drop = FALSE])
rtl_overall <- function(loss, ref, idx) mean(rtl_by_maturity(loss, ref, idx))

# ---- Diebold-Mariano test
# Two-sided DM test with Newey-West standard errors
# Automatic bandwidth, Bartlett kernel and no prewhitening
dm_p <- function(loss1, loss2) {
  d <- loss1 - loss2
  if (all(d == d[1])) return(NA_real_)

  fit <- stats::lm(d ~ 1)
  lag <- min(length(d) - 1L, floor(sandwich::bwNeweyWest(fit, prewhite = FALSE)))
  se <- sqrt(as.numeric(sandwich::NeweyWest(fit, lag = lag, prewhite = FALSE, adjust = FALSE)))
  2 * stats::pnorm(-abs(mean(d) / se))
}

# DM test on daily losses averaged across maturities
dm_p_overall <- function(loss1, loss2, idx) dm_p(rowMeans(loss1[idx, , drop = FALSE]), rowMeans(loss2[idx, , drop = FALSE]))
holm <- function(p) stats::p.adjust(p, "holm")

# ---- Maturity coverage tests
# Christoffersen (1998) coverage tests from Pimentel et al. (2022)
# A hit occurs when y < q
Christoffersen1998 <- function(prob, y, var) {
  n <- length(y); I <- (y < var); n1 <- sum(I); n0 <- n - n1
  n00 <- 0; n01 <- 0; n10 <- 0; n11 <- 0

  for (i in 2:length(y)) {
    if (I[i - 1] == 0 & I[i] == 0) n00 <- n00 + 1
    else if (I[i - 1] == 0 & I[i] == 1) n01 <- n01 + 1
    else if (I[i - 1] == 1 & I[i] == 0) n10 <- n10 + 1
    else n11 <- n11 + 1
  }

  pi01 <- ifelse((n00 + n01) > 0, n01 / (n00 + n01), 0)
  pi11 <- ifelse((n10 + n11) > 0, n11 / (n10 + n11), 0)
  pi2 <- (n01 + n11) / (n00 + n10 + n01 + n11)

  t.uncond <- -2 * (n0 * log(1 - prob) + n1 * log(prob) - (n0 * log(1 - (n1 / n)) + n1 * log(n1 / n)))
  t.indep <- -2 * log((((1 - pi2)^((n00 + n10) / 2) / (1 - pi01)^n00) * ((1 - pi2)^((n00 + n10) / 2) / pi01^n01)) *
    ((pi2^((n01 + n11) / 2) / (1 - pi11)^n10) * (pi2^((n01 + n11) / 2) / pi11^n11)))
  if (is.na(t.indep))
    t.indep <- -2 * ((n00 + n10) * log(1 - pi2) + (n01 + n11) * log(pi2) - (n00 * log(1 - pi01) + n01 * log(pi01) +
      n10 * log(1 - pi11) + n11 * log(pi11)))

  t.cond <- t.uncond + t.indep
  list(t.uncond = t.uncond, t.indep = t.indep, t.cond = t.cond, p.uncond = pchisq(t.uncond, 1, lower.tail = FALSE),
    p.indep = pchisq(t.indep, 1, lower.tail = FALSE), p.cond = pchisq(t.cond, 2, lower.tail = FALSE))
}

# UC, independence and CC p-values
# Use the log-likelihood formula if the independence statistic is invalid
coverage_p <- function(tau, y, q) {
  test <- try(Christoffersen1998(tau, y, q), silent = TRUE)
  if (inherits(test, "try-error")) return(c(UC = NA_real_, IND = NA_real_, CC = NA_real_))
  t_ind <- test$t.indep; p_ind <- test$p.indep; p_cc <- test$p.cond

  if (!(is.finite(t_ind) && t_ind >= 0)) {
    I <- y < q; a <- I[-length(I)]; b <- I[-1]
    k <- c(n00 = sum(!a & !b), n01 = sum(!a & b), n10 = sum(a & !b), n11 = sum(a & b))

    pi01 <- if (k[["n00"]] + k[["n01"]] > 0) k[["n01"]] / (k[["n00"]] + k[["n01"]]) else 0
    pi11 <- if (k[["n10"]] + k[["n11"]] > 0) k[["n11"]] / (k[["n10"]] + k[["n11"]]) else 0
    pi2 <- (k[["n01"]] + k[["n11"]]) / sum(k)

    t_ind <- -2 * ((k[["n00"]] + k[["n10"]]) * log(1 - pi2) + (k[["n01"]] + k[["n11"]]) * log(pi2) -
      (k[["n00"]] * log(1 - pi01) + k[["n01"]] * log(pi01) + k[["n10"]] * log(1 - pi11) + k[["n11"]] * log(pi11)))
    if (is.finite(t_ind) && t_ind >= 0) { p_ind <- pchisq(t_ind, 1, lower.tail = FALSE); p_cc <- pchisq(test$t.uncond + t_ind, 2, lower.tail = FALSE) }
  }
  p <- c(UC = test$p.uncond, IND = p_ind, CC = p_cc); p[!is.finite(p)] <- NA_real_; p
}

# ---- Portfolio coverage tests
# Handle zero transition counts using 0 log(0) = 0 in the CC test
kupiec_p <- function(hits, alpha) {
  n <- length(hits); x <- sum(hits); ph <- x / n
  if (ph <= 0 || ph >= 1) return(1)
  stats::pchisq(-2 * (((n - x) * log(1 - alpha) + x * log(alpha)) - ((n - x) * log(1 - ph) + x * log(ph))), 1, lower.tail = FALSE)
}

xlogp <- function(n, p) if (n == 0) 0 else n * log(p)
cc_p_continuity <- function(hits, alpha) {
  n <- length(hits); a <- hits[-n]; b <- hits[-1]
  n00 <- sum(a == 0 & b == 0); n01 <- sum(a == 0 & b == 1); n10 <- sum(a == 1 & b == 0); n11 <- sum(a == 1 & b == 1)

  p0 <- n01 / (n00 + n01); p1 <- n11 / (n10 + n11); p <- (n01 + n11) / (n - 1)
  lr_ind <- -2 * ((xlogp(n00, 1 - p) + xlogp(n01, p) + xlogp(n10, 1 - p) + xlogp(n11, p)) -
    (xlogp(n00, 1 - p0) + xlogp(n01, p0) + xlogp(n10, 1 - p1) + xlogp(n11, p1)))
  pchisq(qchisq(1 - kupiec_p(hits, alpha), 1) + lr_ind, 2, lower.tail = FALSE)
}

# ---- Dynamic quantile test
# Engle and Manganelli (2004) DQ test with four lags
dq_p <- function(y, q, tau, lags = 4L) {
  n <- length(y); hit <- as.numeric(y <= q) - tau; nh <- sum(y <= q)
  if (nh == 0L || nh == n) return(NA_real_)
  t <- (lags + 1L):n

  X <- cbind(1, sapply(seq_len(lags), function(l) hit[t - l]), q[t]); h <- hit[t]
  qx <- qr(X); if (qx$rank < ncol(X)) return(NA_real_)
  stat <- sum(h * qr.fitted(qx, h)) / (tau * (1 - tau))
  pchisq(stat, df = ncol(X), lower.tail = FALSE)
}

# ---- Tail cells
# Coverage tests and hit rates for each maturity and quantile
tail_cells <- function(q, y, idx, levels = TAILS) {
  rbindlist(lapply(seq_len(ncol(y)), function(j) rbindlist(lapply(levels, function(ti) {
    p <- coverage_p(TAUS[ti], y[idx, j], q[idx, ti, j])
    data.table(maturity = j, tau = TAUS[ti], uc = p[["UC"]], cc = p[["CC"]], ind = p[["IND"]],
      dq = dq_p(y[idx, j], q[idx, ti, j], TAUS[ti]), hit_rate = 100 * mean(y[idx, j] < q[idx, ti, j]))
  }))))
}

rejects <- function(p) !is.na(p) & p < 0.05
passes <- function(p) !is.na(p) & p >= 0.05

# Count rejections and cells passing both UC and CC
coverage_summary <- function(cells) list(uc = sum(rejects(cells$uc)), cc = sum(rejects(cells$cc)), dq = sum(rejects(cells$dq)),
  pass = sum(passes(cells$uc) & passes(cells$cc)))

# ---- Quantile crossing
# Percentage of days with a quantile crossing at any maturity
crossing_pct <- function(q, idx) {
  crossed <- vapply(idx, function(t) any(vapply(seq_len(dim(q)[3]), function(j) any(diff(q[t, , j]) < -1e-12), TRUE)), TRUE)
  100 * mean(crossed)
}

# ---- Model confidence set
# Model confidence set of Hansen, Lunde and Nason (2011)
# T_max statistic with a circular block bootstrap
mcs_pvalues <- function(L, B = 5000L, k = 20L, seed = 20261006L) {
  L <- as.matrix(L); n <- nrow(L); m <- ncol(L); set.seed(seed); nb <- ceiling(n / k)
  Lw <- rbind(L, L[seq_len(k - 1), , drop = FALSE]); cs <- rbind(0, apply(Lw, 2, cumsum))
  block_means <- (cs[(1:n) + k, , drop = FALSE] - cs[1:n, , drop = FALSE]) / k

  starts <- matrix(sample.int(n, B * nb, replace = TRUE), B, nb); boot <- matrix(NA_real_, B, m)
  for (b in 1:B) boot[b, ] <- colMeans(block_means[starts[b, ], , drop = FALSE])
  mean_loss <- colMeans(L); alive <- seq_len(m); p <- rep(NA_real_, m); running <- 0

  while (length(alive) > 1) {
    d_bar <- mean_loss[alive] - mean(mean_loss[alive]); ba <- boot[, alive, drop = FALSE]
    dev <- sweep(ba - rowMeans(ba), 2, d_bar); v <- colMeans(dev^2); t_stat <- d_bar / sqrt(v)
    t_max <- apply(sweep(dev, 2, sqrt(v), "/"), 1, max)
    running <- max(running, mean(t_max >= max(t_stat))); worst <- alive[which.max(t_stat)]
    p[worst] <- running; alive <- setdiff(alive, worst)
  }

  p[alive] <- 1; names(p) <- colnames(L); p
}

# Models retained in the 90% confidence set
in_mcs <- function(losses, idx) mcs_pvalues(sapply(losses, function(L) rowMeans(L[idx, , drop = FALSE]))) >= 0.10
