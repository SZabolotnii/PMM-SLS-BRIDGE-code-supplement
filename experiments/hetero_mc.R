# Heteroskedasticity Monte Carlo for Proposition (Scope of the equivalence).
# Demonstrates the two ways SLS (conditional weighting) and unconditional-body
# PMM2 separate when Var(e|x) depends on x, exactly as the scope proposition predicts:
#
#   Design A (symmetric errors, EFFICIENCY divergence):
#     x symmetric so Cov(x, sigma^2(x)) = 0 -> all estimators stay consistent.
#     Unconditional PMM2 and constant-weight SLS reduce to OLS; the conditional
#     (oracle / variance-model) SLS reduces to WLS with weights 1/sigma^2(x) and
#     is strictly more efficient.  -> RE(WLS) > 1, RE(PMM2_uncond) ~ 1.
#
#   Design B (asymmetric errors, CONSISTENCY divergence):
#     sigma^2(x) monotone in x and x asymmetric so Cov(x, sigma^2(x)) != 0.
#     The unconditional-body PMM2 slope estimating function has population mean
#     h2 * Cov(x, sigma^2(x)) != 0 (h2 ∝ -kappa3 != 0), so PMM2_uncond is
#     INCONSISTENT: its slope bias stays ~constant as n grows while OLS/SLS bias -> 0.
#     SLS with a correct variance model sigma^2(x;tau) stays consistent.
#
# Self-contained base R. Seeded. By default writes a CSV next to this script
# (the committed snapshot); re-runs overwrite raw/tmp/ when OUT is set.

set.seed(20260608)

## ---- estimators -------------------------------------------------------------

ols_slope <- function(x, y) coef(lm(y ~ x))[2]

# Unconditional-body PMM2 (the paper's degree-2 PMM): h = F2^{-1} b fixed from
# OLS-residual central moments; solve sum_i (1,x_i)^T (h1 e_i + h2(e_i^2 - s2)) = 0
# by Newton from OLS.  This is the estimator whose slope eqn has population mean
# h2 * Cov(x, sigma^2(x)).
pmm2_uncond <- function(x, y, iter = 50) {
  fit0 <- lm(y ~ x); b <- coef(fit0); e <- resid(fit0)
  s2 <- mean(e^2); k3 <- mean(e^3); m4 <- mean(e^4)
  F2 <- matrix(c(s2, k3, k3, m4 - s2^2), 2, 2)
  h  <- tryCatch(solve(F2, c(1, 0)), error = function(.) c(1/s2, 0))
  X  <- cbind(1, x); n <- length(y)
  for (t in 1:iter) {
    e  <- y - as.numeric(X %*% b)
    g  <- h[1]*e + h[2]*(e^2 - s2)            # centered polynomial score
    psi <- crossprod(X, g)                    # 2-vector estimating eqn
    w  <- h[1] + 2*h[2]*e                     # d g / d(mu) = -(h1 + 2 h2 e)
    J  <- -crossprod(X, X * w)                # 2x2 Jacobian
    step <- tryCatch(solve(J, psi), error = function(.) rep(0, 2))
    b  <- b - step
    if (max(abs(step)) < 1e-10) break
  }
  b[2]
}

# Feasible conditional SLS, represented by its consistent & efficient core:
# WLS with a fitted variance model sigma^2(x;tau) = exp(tau0 + tau1 x), refit once.
# (Under symmetry this is the oracle SLS; under asymmetry the correct variance
# model keeps the slope consistent -- the conditional construction the proposition
# contrasts with the unconditional PMM body.)
sls_cond <- function(x, y) {
  fit0 <- lm(y ~ x); e <- resid(fit0)
  vm   <- lm(log(pmax(e^2, 1e-8)) ~ x + I(x^2))  # log-variance model (even + monotone)
  s2x  <- exp(fitted(vm))
  coef(lm(y ~ x, weights = 1/s2x))[2]
}

# Oracle WLS with the TRUE conditional variance (best case for conditional SLS).
wls_oracle <- function(x, y, s2x) coef(lm(y ~ x, weights = 1/s2x))[2]

## ---- standardized asymmetric innovation (centered chi^2(3): mean 0, var 1) ---
rz_asym <- function(n) { z <- rchisq(n, 3); (z - 3) / sqrt(6) }   # skew = 2*sqrt(2/3) > 0
rz_sym  <- function(n) rnorm(n)

## ---- one Monte Carlo cell ---------------------------------------------------
b0 <- 2; b1 <- 1.5
run_cell <- function(n, design, M = 2000) {
  est <- matrix(NA_real_, M, 4)
  colnames(est) <- c("OLS", "PMM2_uncond", "SLS_cond", "WLS_oracle")
  for (m in 1:M) {
    if (design == "A") {                       # symmetric, Cov(x,s2(x))=0
      x   <- runif(n, -2.5, 2.5)               # symmetric design
      s2x <- 1 + 0.5 * x^2                      # sigma^2(x), even in x
      e   <- sqrt(s2x) * rz_sym(n)
    } else {                                    # design B: asymmetric, Cov != 0
      x   <- runif(n, 0, 5)                     # asymmetric about its mean
      s2x <- exp(0.4 * (x - 2.5))              # monotone sigma^2(x)
      e   <- sqrt(s2x) * rz_asym(n)
    }
    y <- b0 + b1 * x + e
    est[m, ] <- c(ols_slope(x, y), pmm2_uncond(x, y),
                  sls_cond(x, y), wls_oracle(x, y, s2x))
  }
  bias <- colMeans(est) - b1
  mse  <- colMeans((est - b1)^2)
  re   <- mse["OLS"] / mse
  data.frame(design = design, n = n, estimator = colnames(est),
             bias = as.numeric(bias), rmse = sqrt(as.numeric(mse)),
             RE = as.numeric(re), M = M, row.names = NULL)
}

## ---- sweep ------------------------------------------------------------------
ns <- c(100, 500, 2000)
out <- do.call(rbind, c(
  lapply(ns, run_cell, design = "A"),
  lapply(ns, run_cell, design = "B")
))
out$bias <- round(out$bias, 4); out$rmse <- round(out$rmse, 4); out$RE <- round(out$RE, 3)
print(out, row.names = FALSE)

dest <- Sys.getenv("OUT", unset = "experiments/hetero_mc.csv")
write.csv(out, dest, row.names = FALSE)
cat("\nwrote", dest, "\n")
