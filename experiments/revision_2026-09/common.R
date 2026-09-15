# Shared helpers for the AISM-D-26-00101 revision experiments (2026-09).
# Regression y = b0 + b1 x + e, x ~ U(0,5), estimand = slope b1.
suppressMessages(library(EstemPMM))
suppressMessages(library(parallel))
BETA <- c(2.0, 1.5)
NCORES <- max(1L, min(8L, detectCores() - 2L))

# ---- centred error generators (mean 0, unit-ish variance where convenient) ----
gen_err <- function(n, type) switch(type,
  chisq3  = rchisq(n, 3) - 3,
  gamma1  = rexp(n) - 1,
  gamma2  = rgamma(n, 2, 1) - 2,
  gamma4  = rgamma(n, 4, 1) - 4,
  gamma8  = rgamma(n, 8, 1) - 8,
  lnorm05 = { z <- rlnorm(n, 0, 0.5); (z - exp(0.125)) / sqrt((exp(0.25) - 1) * exp(0.25)) },
  gauss   = rnorm(n),
  unif    = runif(n, -sqrt(3), sqrt(3)),
  beta22  = (rbeta(n, 2, 2) - 0.5) * sqrt(20),
  t10     = rt(n, 10) * sqrt(8 / 10),
  t7      = rt(n, 7) * sqrt(5 / 7),
  t5      = rt(n, 5) * sqrt(3 / 5),
  stop("unknown err type: ", type))

# ---- moments / body / oracle coefficients ----
cmom <- function(e, K) { e <- e - mean(e); sapply(1:K, function(k) mean(e^k)) }
Fb <- function(alpha, S) {
  i <- 1:S
  F <- outer(i, i, Vectorize(function(a, b) alpha[a + b] - alpha[a] * alpha[b]))
  b <- sapply(i, function(k) k * (if (k == 1) 1 else alpha[k - 1]))
  list(F = F, b = b)
}
g_of <- function(alpha, S) {            # variance-reduction coefficient g_S = 1/(sigma^2 b'F^{-1}b)
  r <- Fb(alpha, S)
  h <- tryCatch(solve(r$F, r$b), error = function(z) return(NULL))
  if (is.null(h)) return(NA_real_)
  1 / (alpha[2] * sum(r$b * h))
}
std_cum <- function(a) {                 # standardized cumulants gamma3, gamma4, gamma6 from central moments
  s2 <- a[2]
  c(g3 = a[3] / s2^1.5, g4 = a[4] / s2^2 - 3,
    g6 = a[6] / s2^3 - 15 * a[4] / s2^2 - 10 * (a[3] / s2^1.5)^2 + 30)
}
oracle_table <- function(types, N = 4e6, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(types, function(tp) {
    e <- gen_err(N, tp); a <- cmom(e, 6); sc <- std_cum(a)
    data.frame(err = tp, gamma3 = sc["g3"], gamma4 = sc["g4"], gamma6 = sc["g6"],
               g2 = g_of(a, 2), g3 = g_of(a, 3), row.names = NULL)
  }))
}

# ---- own degree-S PMM regression solver (Newton on the normal system) ----
# hfun(alpha, S) returns the coefficient vector h (allows regularised variants).
pmm_reg <- function(y, X, S, hfun = function(alpha, S) { r <- Fb(alpha, S); solve(r$F, r$b) },
                    outer = 3, newton = 25) {
  beta <- qr.coef(qr(X), y)
  for (it in seq_len(outer)) {
    e <- as.numeric(y - X %*% beta)
    alpha <- cmom(e, 2 * S)
    h <- tryCatch(as.numeric(hfun(alpha, S)), error = function(z) NULL)
    if (is.null(h) || any(!is.finite(h))) return(rep(NA_real_, ncol(X)))
    for (t in seq_len(newton)) {
      e <- as.numeric(y - X %*% beta)
      psi  <- rowSums(sapply(1:S, function(k) h[k] * (e^k - alpha[k])))
      dpsi <- rowSums(sapply(1:S, function(k) h[k] * k * e^(k - 1)))
      G <- crossprod(X, psi); J <- -crossprod(X * dpsi, X)
      step <- tryCatch(solve(J, G), error = function(z) NULL)
      if (is.null(step) || any(!is.finite(step))) return(rep(NA_real_, ncol(X)))
      beta_new <- beta - step
      if (max(abs(step)) < 1e-10) { beta <- beta_new; break }
      beta <- beta_new
    }
  }
  as.numeric(beta)
}

# ---- second-order least squares (Wang & Leblanc), feasible optimal per-observation weight ----
sls_fit <- function(y, x) {
  n <- length(y); ols <- lm(y ~ x); b <- coef(ols); e <- residuals(ols)
  s2 <- mean(e^2); m3 <- mean(e^3); m4 <- mean(e^4); mu <- b[1] + b[2] * x
  W11 <- rep(s2, n); W12 <- 2 * mu * s2 + m3; W22 <- 4 * mu^2 * s2 + 4 * mu * m3 + (m4 - s2^2)
  det <- W11 * W22 - W12^2 + 1e-10
  iW11 <- W22 / det; iW12 <- -W12 / det; iW22 <- W11 / det
  rho <- function(p) { mm <- p[1] + p[2] * x; cbind(y - mm, y^2 - mm^2 - p[3]) }
  obj <- function(p) { r <- rho(p); sum(iW11 * r[, 1]^2 + 2 * iW12 * r[, 1] * r[, 2] + iW22 * r[, 2]^2) }
  o <- optim(c(b, s2), obj, method = "BFGS", control = list(maxit = 600, reltol = 1e-11))
  unname(o$par[2])
}

# ---- two-step efficient GMM on the degree-2 span (4 conditions) or degree-3 span (6 conditions) ----
gmm_fit <- function(y, x, degree = 2) {
  if (!requireNamespace("gmm", quietly = TRUE)) return(NA_real_)
  ols <- lm(y ~ x); r <- residuals(ols)
  if (degree == 2) {
    g <- function(theta, dat) { e <- dat[, 1] - theta[1] - theta[2] * dat[, 2]
      cbind(e, dat[, 2] * e, e^2 - theta[3], dat[, 2] * (e^2 - theta[3])) }
    t0 <- c(coef(ols), mean(r^2))
  } else {
    g <- function(theta, dat) { e <- dat[, 1] - theta[1] - theta[2] * dat[, 2]
      cbind(e, dat[, 2] * e, e^2 - theta[3], dat[, 2] * (e^2 - theta[3]),
            e^3 - theta[4], dat[, 2] * (e^3 - theta[4])) }
    t0 <- c(coef(ols), mean(r^2), mean(r^3))
  }
  fit <- tryCatch(gmm::gmm(g, x = cbind(y, x), t0 = t0, type = "twoStep",
                           wmatrix = "optimal", vcov = "iid"), error = function(e) NULL)
  if (is.null(fit)) NA_real_ else unname(coef(fit)[2])
}

# ---- one Monte-Carlo cell ----
run_cell <- function(n, etype, M, estimators, seed_base = 20260915L) {
  set.seed(seed_base + n * 7L + sum(utf8ToInt(etype)))
  out <- matrix(NA_real_, M, length(estimators), dimnames = list(NULL, names(estimators)))
  g6hat <- numeric(M)
  for (m in seq_len(M)) {
    x <- runif(n, 0, 5); e <- gen_err(n, etype); y <- BETA[1] + BETA[2] * x + e
    X <- cbind(1, x)
    g6hat[m] <- std_cum(cmom(residuals(lm.fit(X, y)), 6))["g6"]
    for (nm in names(estimators))
      out[m, nm] <- tryCatch(estimators[[nm]](y, x, X), error = function(z) NA_real_)
  }
  mse <- apply(out, 2, function(v) mean((v - BETA[2])^2, na.rm = TRUE))
  list(n = n, err = etype, M = M, mse = mse, RE = mse["ols"] / mse,
       se_RE = re_boot_se(out, "ols", BETA[2]),
       bias = apply(out, 2, function(v) mean(v, na.rm = TRUE) - BETA[2]),
       conv = apply(out, 2, function(v) mean(!is.na(v))), sd_g6hat = sd(g6hat, na.rm = TRUE),
       draws = out)
}

# ---- Monte-Carlo standard error of RE = MSE(ref)/MSE(est) by a paired bootstrap over replications ----
# The same replications enter numerator and denominator (common random numbers), so the paired
# resampling of rows is the right uncertainty for the ratio. B = 500 resamples, fixed seed.
re_boot_se <- function(draws, ref = "ols", truth = BETA[2], B = 500L, seed = 1L) {
  sq <- (draws - truth)^2
  set.seed(seed)
  M <- nrow(sq)
  bs <- replicate(B, { i <- sample.int(M, M, replace = TRUE)
    m <- colMeans(sq[i, , drop = FALSE], na.rm = TRUE); m[ref] / m })
  if (is.null(dim(bs))) bs <- matrix(bs, nrow = 1, dimnames = list(colnames(sq), NULL))
  apply(bs, 1, sd)
}
