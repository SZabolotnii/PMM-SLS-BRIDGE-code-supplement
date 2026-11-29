#!/usr/bin/env Rscript
# Pilot MC of the original submission: generator of Supplement Tables S2 (asymmetric
# laws: PMM2, SLS, GMM2, cor(PMM2,SLS)), S5 (uniform: SLS, GMM2, PMM3) and S6 (Gaussian
# control), and of the summaries that figures/make_figures.R draws.
# Run from the repository root, as used for the tables:
#   Rscript experiments/pilot_pmm_sls.R 500 50,100,200,500,1000
# Writes experiments/pilot_pmm_sls_results.csv (or $OUT). Added to the code supplement in
# the round-2 revision (AISM-D-26-00101R1, Reviewer 1 minor 6); the estimating code is
# unchanged from the pilot. The pilot ran EstemPMM 0.4.0; PMM2/PMM3 columns may differ
# in the last digits under EstemPMM 0.5.0, the SLS and GMM columns do not depend on it.
# H1 (equivalence): on ASYMMETRIC errors, PMM2 and SLS gain the same over OLS
#                   (both exploit gamma3) -> RE(PMM2) ~ RE(SLS) ~ 1/g2_theory.
# H2 (reserve):     on SYMMETRIC PLATYKURTIC errors SLS = OLS (no skew to use),
#                   but PMM3 still gains (exploits gamma4<0) -> a regime SLS
#                   structurally cannot reach.
# Engine: R 4.5.3 + EstemPMM 0.4.0 (CRAN, verified PMM). SLS implemented here
# (Wang-Leblanc basic second-order least squares). GMM optional (gmm pkg).
suppressMessages(library(EstemPMM))
HAS_GMM <- requireNamespace("gmm", quietly = TRUE)

args <- commandArgs(trailingOnly = TRUE)
M    <- if (length(args) >= 1) as.integer(args[1]) else 500L   # reps
NS   <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(50L,100L,200L,500L)
SEED <- 20260602L
BETA <- c(2.0, 1.5)   # intercept, slope (estimand = slope BETA[2])

# ---- Second-order least squares (Wang & Leblanc 2008), two-step optimal weight ----
# rho_i(theta) = ( y_i - mu_i , y_i^2 - mu_i^2 - sigma^2 ),  mu_i = b0 + b1 x_i.
# theta_SLS = argmin sum_i rho_i' W rho_i,  W = {(1/n) sum rho_i rho_i'}^{-1}.
# The off-diagonal of W^{-1} is E[e^3]=mu3 (skewness) — the coupling that lets the
# 2nd-moment equation inform b1 and gives SLS its gain over OLS. (W=I corrupts b1
# because the high-variance 2nd-moment term dominates — that was the smoke bug.)
sls_fit <- function(y, x) {
  n <- length(y); ols <- lm(y ~ x); b <- coef(ols); e <- residuals(ols)
  s2 <- mean(e^2); m3 <- mean(e^3); m4 <- mean(e^4); mu <- b[1] + b[2]*x
  # optimal per-observation weight W_i = {E[rho rho'|x_i]}^{-1}, with
  # rho2 = 2 mu e + e^2 - s2  ->  the conditional (co)variances depend on mu(x_i):
  W11 <- rep(s2, n); W12 <- 2*mu*s2 + m3; W22 <- 4*mu^2*s2 + 4*mu*m3 + (m4 - s2^2)
  det <- W11*W22 - W12^2 + 1e-10
  iW11 <- W22/det; iW12 <- -W12/det; iW22 <- W11/det     # entries of W_i
  rho <- function(p) { mm <- p[1] + p[2]*x; cbind(y - mm, y^2 - mm^2 - p[3]) }
  obj <- function(p) { r <- rho(p)
    sum(iW11*r[,1]^2 + 2*iW12*r[,1]*r[,2] + iW22*r[,2]^2) }
  o <- optim(c(b, s2), obj, method = "BFGS", control = list(maxit = 600, reltol = 1e-11))
  unname(o$par[2])
}

# ---- GMM (optional, over-identified: E[e]=0,E[xe]=0,E[e^2-s2]=0,E[e^3-m3]=0) ----
gmm_fit <- function(y, x) {
  if (!HAS_GMM) return(NA_real_)
  g <- function(theta, dat) {
    yy <- dat[,1]; xx <- dat[,2]
    mu <- theta[1] + theta[2]*xx; e <- yy - mu
    cbind(e, xx*e, e^2 - theta[3], xx*(e^2 - theta[3]))   # 4 cond, 3 params -> over-identified
  }
  ols <- lm(y ~ x); r <- residuals(ols)
  t0 <- c(coef(ols), mean(r^2))
  fit <- tryCatch(gmm::gmm(g, x = cbind(y, x), t0 = t0, type = "twoStep",
                           wmatrix = "optimal", vcov = "iid"),
                  error = function(e) NULL)
  if (is.null(fit)) NA_real_ else unname(coef(fit)[2])
}

# ---- centered error generators (mean 0) ----
gen_err <- function(n, type) switch(type,
  chisq3 = rchisq(n, 3) - 3,                 # asym: g3=1.633, g4=4   -> g2=0.556
  gamma2 = rgamma(n, 2, 1) - 2,              # asym: g3=1.414, g4=3   -> g2=0.600
  gauss  = rnorm(n),                         # control: g2=1
  unif   = runif(n, -sqrt(3), sqrt(3)),      # sym platykurtic: g4=-1.2 (PMM3 regime)
  stop("unknown err type"))

g2_theory <- function(type) switch(type,           # PMM2 variance-reduction (theory)
  chisq3 = 1 - (sqrt(8/3))^2 / (2 + 12/3),
  gamma2 = 1 - (2/sqrt(2))^2 / (2 + 6/2),
  gauss  = 1, unif = 1, NA_real_)

run_cell <- function(n, etype, M, ests) {
  set.seed(SEED + n*7L + sum(utf8ToInt(etype)))   # full-string key: no gamma2/gauss collision
  out <- matrix(NA_real_, M, length(ests), dimnames = list(NULL, ests))
  for (m in seq_len(M)) {
    x <- runif(n, 0, 5); y <- BETA[1] + BETA[2]*x + gen_err(n, etype)
    df <- data.frame(y = y, x = x)
    if ("ols"  %in% ests) out[m,"ols"]  <- coef(lm(y ~ x, df))[2]
    if ("pmm2" %in% ests) out[m,"pmm2"] <- tryCatch(coef(lm_pmm2(y ~ x, data = df))[2], error = function(e) NA)
    if ("pmm3" %in% ests) out[m,"pmm3"] <- tryCatch(coef(lm_pmm3(y ~ x, data = df))[2], error = function(e) NA)
    if ("sls"  %in% ests) out[m,"sls"]  <- tryCatch(sls_fit(y, x),  error = function(e) NA)
    if ("gmm"  %in% ests) out[m,"gmm"]  <- tryCatch(gmm_fit(y, x),  error = function(e) NA)
  }
  bias <- apply(out, 2, function(v) mean(v, na.rm = TRUE) - BETA[2])
  mse  <- apply(out, 2, function(v) mean((v - BETA[2])^2, na.rm = TRUE))
  conv <- apply(out, 2, function(v) mean(!is.na(v)))
  re   <- mse["ols"] / mse
  # paired PMM2 vs SLS equivalence diagnostic (H1): per-dataset diff + correlation
  pdiff <- NA_real_; pse <- NA_real_; pcor <- NA_real_
  if (all(c("pmm2","sls") %in% ests)) {
    dd <- out[,"pmm2"] - out[,"sls"]; k <- sum(!is.na(dd))
    pdiff <- mean(dd, na.rm = TRUE); pse <- sd(dd, na.rm = TRUE)/sqrt(k)
    pcor <- cor(out[,"pmm2"], out[,"sls"], use = "complete.obs")
  }
  data.frame(n = n, err = etype, est = ests, M = M,
             bias = round(bias[ests], 4), mse = signif(mse[ests], 4),
             RE_vs_OLS = round(re[ests], 3), conv = round(conv[ests], 3),
             g2_theory = round(g2_theory(etype), 3),
             RE_theory = round(1/g2_theory(etype), 3),
             diff_p2_sls = round(pdiff, 5), se_diff = round(pse, 5),
             cor_p2_sls = round(pcor, 4), row.names = NULL)
}

cat(sprintf("== Pilot pmm-sls-bridge | EstemPMM %s | gmm=%s | M=%d | seed=%d ==\n",
            as.character(packageVersion("EstemPMM")), HAS_GMM, M, SEED))
ests_asym <- c("ols","pmm2","sls", if (HAS_GMM) "gmm")
ests_sym  <- c("ols","sls","pmm3", if (HAS_GMM) "gmm")
res <- list()
for (n in NS) {
  res[[length(res)+1]] <- run_cell(n, "chisq3", M, ests_asym)  # Block A
  res[[length(res)+1]] <- run_cell(n, "gamma2", M, ests_asym)  # Block A
  res[[length(res)+1]] <- run_cell(n, "unif",   M, ests_sym)   # Block B
  res[[length(res)+1]] <- run_cell(n, "gauss",  M, c("ols","pmm2","sls")) # control
}
tab <- do.call(rbind, res)
print(tab, row.names = FALSE)
dest <- Sys.getenv("OUT", unset = "experiments/pilot_pmm_sls_results.csv")
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
write.csv(tab, dest, row.names = FALSE)
cat("\nsaved", dest, "\n")
