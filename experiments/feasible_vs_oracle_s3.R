# Feasible (sample-split) vs oracle degree-S PMM location estimator.
# Point: feasible h_hat = F3_hat^{-1} b_hat depends on estimated m5,m6, whose
# sampling variance (~ m10/n, m12/n) is enormous at small n. So the FEASIBLE
# degree-3 RE sits far below the oracle ceiling 1/g3 until n is large, and the
# degree-3 penalty is worse than the degree-2 penalty. Sample-splitting (pilot
# estimates h+centering moments, applied to an independent main sample) avoids
# the pure-location plug-in degeneracy while exposing the moment-estimation cost.
set.seed(11)
central_moments <- function(e, K){ e <- e - mean(e); sapply(1:K, function(k) mean(e^k)) }
hb <- function(alpha, S){
  i <- 1:S
  F <- outer(i, i, Vectorize(function(a,b) alpha[a+b] - alpha[a]*alpha[b]))
  b <- sapply(i, function(k) k * (if (k==1) 1 else alpha[k-1]))
  h <- tryCatch(as.numeric(solve(F, b)), error = function(z) NULL)
  list(h = h, b = b, F = F)
}
# Tikhonov-regularized coefficients: (F + lambda I) h = b, lambda scaled to the
# body's diagonal so it is invariant to the moment scale. Stabilizes the degree-3
# plug-in at small n, where F_hat (driven by m5,m6) is poorly conditioned.
hb_ridge <- function(alpha, S, lam0 = 0.1){
  r <- hb(alpha, S); lam <- lam0 * mean(diag(r$F))
  h <- tryCatch(as.numeric(solve(r$F + lam * diag(S), r$b)), error = function(z) NULL)
  list(h = h, b = r$b, F = r$F)
}
# Asymptotic relative efficiency 1/g_S = sigma^2 b' F^{-1} b. (Until 2026-11-26 this returned
# g_S itself, so the inv_g2/inv_g3 columns of feasible_s3.csv held g_S; AISM round-2 report.)
oracle_invg <- function(alpha, S){ r <- hb(alpha, S); alpha[2]*as.numeric(t(r$b)%*%solve(r$F)%*%r$b) }
pmm_newton <- function(x, h, alpha, S, iter = 50){
  if (is.null(h)) return(mean(x))
  n <- length(x); i <- 1:S; mu <- mean(x); mu0 <- mu; sdn <- sd(x)/sqrt(n)
  for (t in 1:iter){
    f  <-  sum(sapply(i, function(k) h[k]*(sum((x-mu)^k) - n*alpha[k])))
    fp <- -sum(sapply(i, function(k) h[k]*k*sum((x-mu)^(k-1))))
    if (!is.finite(f) || !is.finite(fp) || abs(fp) < 1e-10) break
    step <- f/fp; if (abs(step) > 5*sdn) step <- sign(step)*5*sdn
    mu <- mu - step
    if (abs(mu - mu0) > 20*sdn) { mu <- mu0; break }
    if (abs(step) < 1e-11) break
  }
  if (!is.finite(mu)) mu0 else mu
}
g6_std <- function(a) a[6]/a[2]^3 - 15*a[4]/a[2]^2 - 10*(a[3]/a[2]^1.5)^2 + 30  # standardized 6th cumulant

dists <- list("chi2(3)" = function(n) rchisq(n,3), "Gamma(2)" = function(n) rgamma(n,2,1))
M <- 1500; ns <- c(50, 100, 200, 500, 2000)
rows <- list()
cat(sprintf("%-9s %6s | %8s %8s %11s | %7s %7s | %9s\n",
            "dist","n","feasRE2","feasRE3","feasRE3_rdg","1/g2","1/g3","SD(g6hat)"))
for (nm in names(dists)){
  big <- dists[[nm]](2e7); mu_true <- mean(big); alpha <- central_moments(big, 6)
  ig2 <- oracle_invg(alpha,2); ig3 <- oracle_invg(alpha,3); g6_true <- g6_std(alpha)
  for (n in ns){
    o2 <- f2 <- f3 <- f3r <- g6h <- numeric(M)
    for (mm in 1:M){
      pilot <- dists[[nm]](n); main <- dists[[nm]](n)
      ah <- central_moments(pilot, 6); g6h[mm] <- g6_std(ah)
      r2 <- hb(ah, 2); r3 <- hb(ah, 3); r3r <- hb_ridge(ah, 3)
      o2[mm] <- (mean(main) - mu_true)^2
      f2[mm] <- (pmm_newton(main, r2$h, ah, 2) - mu_true)^2
      f3[mm] <- (pmm_newton(main, r3$h, ah, 3) - mu_true)^2
      f3r[mm] <- (pmm_newton(main, r3r$h, ah, 3) - mu_true)^2
    }
    cat(sprintf("%-9s %6d | %8.3f %8.3f %11.3f | %7.3f %7.3f | %9.1f\n",
                nm, n, mean(o2)/mean(f2), mean(o2)/mean(f3), mean(o2)/mean(f3r),
                ig2, ig3, sd(g6h)))
    rows[[length(rows)+1]] <- data.frame(
      dist = nm, n = n, feasRE2 = mean(o2)/mean(f2), feasRE3 = mean(o2)/mean(f3),
      feasRE3_ridge = mean(o2)/mean(f3r), inv_g2 = ig2, inv_g3 = ig3,
      sd_g6hat = sd(g6h), gamma6_true = g6_true, M = M)
  }
  cat(sprintf("# %-9s true gamma6=%.1f\n", nm, g6_true))
}
out <- do.call(rbind, rows)
dest <- Sys.getenv("OUT", unset = "experiments/feasible_s3.csv")
write.csv(out, dest, row.names = FALSE); cat("\nwrote", dest, "\n")
