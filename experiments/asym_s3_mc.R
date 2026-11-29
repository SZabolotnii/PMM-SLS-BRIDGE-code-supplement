# Oracle degree-S PMM location estimator (asymmetric), Newton from the mean.
# Confirms empirical RE -> 1/g_S, validating the closed-form g_S for ASYMMETRIC
# errors (at S=3, g_3 depends on gamma3..gamma6). Writes a reproducible CSV with
# a bootstrap SE per cell and a Newton-fallback audit count.
#
# FIX vs v1 (asym_s3_mc.R): v1 estimated alpha_k from the SAME sample at mu0=mean,
# so f(mu)=sum_k h_k[sum(x-mu)^k - n*m_k] was identically 0 at mu=mean
# (sum(x-mean)^k == n*m_k by construction) -> root at the mean -> RE=1.0. Here
# alpha_k and h=F_S^{-1}b are the TRUE (oracle) moments from a huge reference
# sample, so the PMM root genuinely differs from the mean.
#
# SCALE NOTE: g_S and hence RE are scale-invariant (RE is a ratio of variances;
# hg_S divides by alpha[2]). Running in raw distribution units is therefore
# equivalent to the sigma=1 closed form -- no standardization needed here.
set.seed(606)

central_moments <- function(e, K){ e <- e - mean(e); sapply(1:K, function(k) mean(e^k)) }

# optimal h = F_S^{-1} b and g_S from true central moments alpha (alpha[k]=alpha_k)
hg_S <- function(alpha, S){
  i <- 1:S
  F <- outer(i, i, Vectorize(function(a,b) alpha[a+b] - alpha[a]*alpha[b]))
  b <- sapply(i, function(k) k * (if (k==1) 1 else alpha[k-1]))   # b_k = k*alpha_{k-1}, alpha_0=1
  Finv <- solve(F)
  list(h = as.numeric(Finv %*% b), g = 1/(alpha[2] * as.numeric(t(b) %*% Finv %*% b)))
}

# Newton PMM location: solve sum_v sum_k h_k[(x_v-mu)^k - alpha_k] = 0, damped + guarded.
# Returns list(mu, capped, fellback) so the run is auditable.
pmm_newton <- function(x, h, alpha, S, iter = 50){
  n <- length(x); i <- 1:S; mu <- mean(x); mu0 <- mu; sdn <- sd(x)/sqrt(n)
  capped <- FALSE; fellback <- FALSE
  for (t in 1:iter){
    f  <-  sum(sapply(i, function(k) h[k]*(sum((x-mu)^k) - n*alpha[k])))
    fp <- -sum(sapply(i, function(k) h[k]*k*sum((x-mu)^(k-1))))
    if (!is.finite(f) || !is.finite(fp) || abs(fp) < 1e-10) break
    step <- f/fp
    if (abs(step) > 5*sdn) { step <- sign(step)*5*sdn; capped <- TRUE }
    mu <- mu - step
    if (abs(mu - mu0) > 20*sdn) { mu <- mu0; fellback <- TRUE; break }
    if (abs(step) < 1e-11) break
  }
  list(mu = if (!is.finite(mu)) mu0 else mu, capped = capped, fellback = fellback)
}

# bootstrap SE of RE = mean(o2)/mean(p2) over paired squared errors
boot_se <- function(o2, p2, B = 1000){
  M <- length(o2); rr <- numeric(B)
  for (b in 1:B){ idx <- sample.int(M, M, replace = TRUE); rr[b] <- mean(o2[idx])/mean(p2[idx]) }
  sd(rr)
}

dists <- list(
  "chi2(2)=Exp" = function(n) rchisq(n,2),
  "chi2(3)"     = function(n) rchisq(n,3),
  "Gamma(2)"    = function(n) rgamma(n,2,1),
  "Gamma(1.2)"  = function(n) rgamma(n,1.2,1)
)
M <- 10000; ns <- c(200, 1000, 4000)
out <- data.frame()
cat(sprintf("%-12s %5s | %14s %14s | %7s %7s | cap/fb\n",
            "dist","n","RE_PMM2(SE)","RE_PMM3(SE)","1/g2","1/g3"))
for (nm in names(dists)){
  big <- dists[[nm]](2e7); mu_true <- mean(big)
  alpha <- central_moments(big, 6)
  s2 <- hg_S(alpha, 2); s3 <- hg_S(alpha, 3)
  for (n in ns){
    o2 <- p2 <- p3 <- numeric(M); cap <- fb <- 0L
    for (mm in 1:M){
      x <- dists[[nm]](n)
      o2[mm] <- (mean(x) - mu_true)^2
      r2 <- pmm_newton(x, s2$h, alpha, 2); r3 <- pmm_newton(x, s3$h, alpha, 3)
      p2[mm] <- (r2$mu - mu_true)^2; p3[mm] <- (r3$mu - mu_true)^2
      cap <- cap + r3$capped; fb <- fb + r3$fellback
    }
    re2 <- mean(o2)/mean(p2); re3 <- mean(o2)/mean(p3)
    se2 <- boot_se(o2, p2); se3 <- boot_se(o2, p3)
    cat(sprintf("%-12s %5d | %7.3f(%.3f) %7.3f(%.3f) | %7.3f %7.3f | %d/%d\n",
                nm, n, re2, se2, re3, se3, 1/s2$g, 1/s3$g, cap, fb))
    out <- rbind(out, data.frame(
      dist=nm, n=n, RE_PMM2=re2, SE_PMM2=se2, RE_PMM3=re3, SE_PMM3=se3,
      inv_g2=1/s2$g, inv_g3=1/s3$g, newton_capped=cap, newton_fallback=fb, M=M))
  }
}
# Default destination is the committed snapshot next to this script (run from the repository
# root), as for the other scripts; set OUT to write elsewhere. Until 2026-11-26 this wrote to
# raw/tmp/ without creating it (AISM round-2 report, minor 5).
dest <- Sys.getenv("OUT", unset = "experiments/asym_s3_mc_results.csv")
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
write.csv(out, dest, row.names = FALSE)
cat("\nwrote", dest, "\n")
