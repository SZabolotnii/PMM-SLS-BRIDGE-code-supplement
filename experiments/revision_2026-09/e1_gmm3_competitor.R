#!/usr/bin/env Rscript
# E1 — Reviewer 2, point 2: is the degree-three reserve reachable by efficient GMM on the
# degree-three span {e, xe, e^2-s2, x(e^2-s2), e^3-m3, x(e^3-m3)}?  Adds GMM3 next to GMM2,
# SLS, PMM2, PMM3 (EstemPMM) and reports RE vs OLS and the paired PMM3-GMM3 agreement.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "common.R"))
args <- commandArgs(trailingOnly = TRUE)
M  <- if (length(args) >= 1) as.integer(args[1]) else 1000L
NS <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(50L, 100L, 200L, 500L, 1000L)
OUT <- Sys.getenv("OUT", "experiments/revision_2026-09/e1_gmm3_competitor.csv")
ERRS <- c("chisq3", "gamma2", "unif", "gauss")

ests <- list(
  ols  = function(y, x, X) qr.coef(qr(X), y)[2],
  pmm2 = function(y, x, X) coef(lm_pmm2(y ~ x, data = data.frame(y = y, x = x)))[2],
  # general degree-3 PMM (full F3 body; common.R::pmm_reg). EstemPMM::lm_pmm3 is the SYMMETRIC
  # variant (even-moment body) and is kept as a separate column for the symmetric cells only.
  pmm3 = function(y, x, X) pmm_reg(y, X, 3)[2],
  pmm3_sym_estem = function(y, x, X) coef(lm_pmm3(y ~ x, data = data.frame(y = y, x = x)))[2],
  sls  = function(y, x, X) sls_fit(y, x),
  gmm2 = function(y, x, X) gmm_fit(y, x, 2),
  gmm3 = function(y, x, X) gmm_fit(y, x, 3))

cells <- expand.grid(n = NS, err = ERRS, stringsAsFactors = FALSE)
orc <- oracle_table(ERRS)
res <- mclapply(seq_len(nrow(cells)), function(i) {
  r <- run_cell(cells$n[i], cells$err[i], M, ests)
  d <- r$draws
  ok <- complete.cases(d[, c("pmm3", "gmm3")])
  data.frame(n = r$n, err = r$err, M = M, est = names(r$RE),
             RE = round(as.numeric(r$RE), 3), se_RE = round(as.numeric(r$se_RE), 3),
             bias = round(as.numeric(r$bias), 4),
             conv = round(as.numeric(r$conv), 3),
             cor_pmm3_gmm3 = round(cor(d[ok, "pmm3"], d[ok, "gmm3"]), 4),
             diff_pmm3_gmm3 = round(mean(d[ok, "pmm3"] - d[ok, "gmm3"]), 5),
             se_diff = round(sd(d[ok, "pmm3"] - d[ok, "gmm3"]) / sqrt(sum(ok)), 5),
             inv_g2 = round(1 / orc$g2[orc$err == r$err], 3),
             inv_g3 = round(1 / orc$g3[orc$err == r$err], 3), row.names = NULL)
}, mc.cores = NCORES)
tab <- do.call(rbind, res)
print(tab, row.names = FALSE)
write.csv(tab, OUT, row.names = FALSE); cat("\nwrote", OUT, "\n")
