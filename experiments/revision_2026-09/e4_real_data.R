#!/usr/bin/env Rscript
# E4 — Reviewer 2, point 4 / Reviewer 1, point 12: two public regression data sets with
# non-Gaussian OLS residuals, (i) point estimates OLS / PMM2 / PMM3 / SLS with paired case-bootstrap
# SEs, (ii) a residual-calibrated Monte Carlo (errors resampled from the centred OLS residuals,
# design resampled from the observed x) at the data's own n and at n = 1000.
#   cars     (datasets): dist ~ speed,        n = 50,  right-skewed residuals (asymmetric regime)
#   faithful (datasets): eruptions ~ waiting, n = 272, bimodal / platykurtic residuals (symmetric regime)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "common.R"))
suppressMessages(library(lmtest))
args <- commandArgs(trailingOnly = TRUE)
B  <- if (length(args) >= 1) as.integer(args[1]) else 2000L     # bootstrap replications
MC <- if (length(args) >= 2) as.integer(args[2]) else 2000L     # calibrated MC replications
OUT <- Sys.getenv("OUT", "experiments/revision_2026-09/e4_real_data")

fits <- function(y, x) {
  X <- cbind(1, x)
  # pmm2 / pmm3 = general degree-S plug-in (full body, common.R::pmm_reg); pmm2_estem = EstemPMM cross-check.
  c(ols = unname(qr.coef(qr(X), y)[2]),
    pmm2 = tryCatch(pmm_reg(y, X, 2)[2], error = function(e) NA_real_),
    pmm3 = tryCatch(pmm_reg(y, X, 3)[2], error = function(e) NA_real_),
    pmm2_estem = tryCatch(unname(coef(lm_pmm2(y ~ x, data = data.frame(y = y, x = x)))[2]), error = function(e) NA_real_),
    sls  = tryCatch(sls_fit(y, x), error = function(e) NA_real_))
}

analyse <- function(name, y, x) {
  n <- length(y); ols <- lm(y ~ x); e <- residuals(ols); a <- cmom(e, 6); sc <- std_cum(a)
  bp <- bptest(ols)$p.value
  g2 <- g_of(a, 2); g3 <- g_of(a, 3)
  pt <- fits(y, x)
  set.seed(101)
  bs <- t(replicate(B, { i <- sample.int(n, n, replace = TRUE); fits(y[i], x[i]) }))
  se <- apply(bs, 2, sd, na.rm = TRUE)
  cat(sprintf("\n== %s: n=%d  gamma3=%.2f gamma4=%.2f gamma6=%.1f  BP p=%.3f  1/g2=%.2f 1/g3=%.2f\n",
              name, n, sc["g3"], sc["g4"], sc["g6"], bp, 1 / g2, 1 / g3))
  print(round(rbind(estimate = pt, boot_se = se, se_ratio_vs_ols = se["ols"] / se), 4))
  # residual-calibrated Monte Carlo
  ec <- e - mean(e); beta <- coef(ols)
  mc <- function(nn) {
    set.seed(202)
    d <- t(replicate(MC, { xx <- sample(x, nn, replace = TRUE); yy <- beta[1] + beta[2] * xx + sample(ec, nn, replace = TRUE)
      fits(yy, xx) }))
    mse <- apply(d, 2, function(v) mean((v - beta[2])^2, na.rm = TRUE))
    c(n = nn, RE = round(mse["ols"] / mse, 3), se = round(re_boot_se(d, "ols", beta[2]), 3),
      conv = round(apply(d, 2, function(v) mean(!is.na(v))), 3))
  }
  cal <- rbind(mc(n), mc(1000L))
  cat("residual-calibrated MC (RE vs OLS):\n"); print(cal)
  list(summary = data.frame(dataset = name, n = n, gamma3 = sc["g3"], gamma4 = sc["g4"], gamma6 = sc["g6"],
                            bp_p = bp, inv_g2 = 1 / g2, inv_g3 = 1 / g3,
                            t(pt), t(setNames(se, paste0("se_", names(se)))), row.names = NULL),
       calibrated = data.frame(dataset = name, cal, row.names = NULL))
}

r1 <- analyse("cars", datasets::cars$dist, datasets::cars$speed)
r2 <- analyse("faithful", datasets::faithful$eruptions, datasets::faithful$waiting)
write.csv(rbind(r1$summary, r2$summary), paste0(OUT, "_summary.csv"), row.names = FALSE)
write.csv(rbind(r1$calibrated, r2$calibrated), paste0(OUT, "_calibrated.csv"), row.names = FALSE)
cat("\nwrote", paste0(OUT, "_{summary,calibrated}.csv"), "\n")
