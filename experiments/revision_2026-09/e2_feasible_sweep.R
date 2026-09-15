#!/usr/bin/env Rscript
# E2 — Reviewer 1, point 12 / minor 6: feasible (EstemPMM plug-in) PMM2 and PMM3 against OLS
# over a grid of sample size x skewness x kurtosis x tail, with the oracle 1/g2, 1/g3 and the
# Monte-Carlo sd of the estimated sixth standardized cumulant reported alongside.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "common.R"))
args <- commandArgs(trailingOnly = TRUE)
M  <- if (length(args) >= 1) as.integer(args[1]) else 1000L
NS <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(50L, 100L, 200L, 500L, 1000L, 2000L)
OUT <- Sys.getenv("OUT", "experiments/revision_2026-09/e2_feasible_sweep.csv")
ERRS <- c("gamma1", "gamma2", "gamma4", "gamma8", "lnorm05", "unif", "beta22", "t10", "t7", "t5", "gauss")

# pmm2 / pmm3 = general degree-S plug-in (full F_S body, common.R::pmm_reg); pmm2_estem = EstemPMM
# cross-check. EstemPMM::lm_pmm3 is the SYMMETRIC (even-moment) variant and is not used on skewed laws.
ests <- list(
  ols  = function(y, x, X) qr.coef(qr(X), y)[2],
  pmm2 = function(y, x, X) pmm_reg(y, X, 2)[2],
  pmm3 = function(y, x, X) pmm_reg(y, X, 3)[2],
  pmm2_estem = function(y, x, X) coef(lm_pmm2(y ~ x, data = data.frame(y = y, x = x)))[2])

cells <- expand.grid(n = NS, err = ERRS, stringsAsFactors = FALSE)
orc <- oracle_table(ERRS)
res <- mclapply(seq_len(nrow(cells)), function(i) {
  r <- run_cell(cells$n[i], cells$err[i], M, ests)
  o <- orc[orc$err == r$err, ]
  data.frame(n = r$n, err = r$err, M = M,
             gamma3 = round(o$gamma3, 3), gamma4 = round(o$gamma4, 3), gamma6 = round(o$gamma6, 2),
             inv_g2 = round(1 / o$g2, 3), inv_g3 = round(1 / o$g3, 3),
             RE_pmm2 = round(as.numeric(r$RE["pmm2"]), 3), se_pmm2 = round(as.numeric(r$se_RE["pmm2"]), 3),
             RE_pmm3 = round(as.numeric(r$RE["pmm3"]), 3), se_pmm3 = round(as.numeric(r$se_RE["pmm3"]), 3),
             RE_pmm2_estem = round(as.numeric(r$RE["pmm2_estem"]), 3),
             conv_pmm2 = round(as.numeric(r$conv["pmm2"]), 3), conv_pmm3 = round(as.numeric(r$conv["pmm3"]), 3),
             sd_g6hat = round(r$sd_g6hat, 2), row.names = NULL)
}, mc.cores = NCORES)
tab <- do.call(rbind, res)
print(tab, row.names = FALSE)
write.csv(tab, OUT, row.names = FALSE); cat("\nwrote", OUT, "\n")
