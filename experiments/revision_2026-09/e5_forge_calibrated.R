#!/usr/bin/env Rscript
# E5 — portfolio-calibrated error law (Reviewer 1, point 12: "a calibrated analysis based on an
# empirical residual distribution"; Reviewer 2, point 4). Raw drilling telemetry violates A1 (serial
# dependence: lag-1 residual autocorrelation 0.35-0.80 on FORGE 58-32), so the data are NOT used as a
# regression sample. Instead the empirical error law is extracted: per 500-ft depth window on the
# dominant RPM plateau, OLS of ROP on WOB, AR(1) prewhitening of the residuals, standardised
# innovations pooled over windows. That law is then used in a residual-calibrated Monte Carlo of the
# paper's design (x ~ U(0,5), beta = (2, 1.5)) with OLS, PMM2, PMM3 (general), SLS, GMM3.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "common.R"))
args <- commandArgs(trailingOnly = TRUE)
M  <- if (length(args) >= 1) as.integer(args[1]) else 2000L
OUT <- Sys.getenv("OUT", "experiments/revision_2026-09/e5_forge_calibrated")
# Data: Utah FORGE well 58-32 processed 1-ft Pason log, CC BY 4.0, from the Geothermal Data
# Repository, "Utah FORGE: Drilling Data for Student Competition", doi:10.15121/1495411
# (https://doi.org/10.15121/1495411), file Well_58-32_processed_pason_log.csv. Download it and
# set FORGE_CSV to its path (default: data/ under the directory the script is run from).
D <- Sys.getenv("FORGE_CSV", "data/Well_58-32_processed_pason_log.csv")
if (!file.exists(D))
  stop("FORGE log not found at '", D, "'. Download Well_58-32_processed_pason_log.csv from ",
       "https://doi.org/10.15121/1495411 and set FORGE_CSV to its path.", call. = FALSE)

w <- read.csv(D, check.names = FALSE)
d <- data.frame(depth = w[["Depth(ft)"]], rop = w[["ROP(1 ft)"]], wob = w[["weight on bit (k-lbs)"]], rpm = w[["Rotary Speed (rpm)"]])
d <- d[is.finite(d$rop) & is.finite(d$wob) & d$rop > 0 & d$wob > 0 & is.finite(d$rpm) & d$rpm > 0, ]
d$rpm_bin <- round(d$rpm / 10) * 10
innov <- c(); win_rows <- list()
for (w0 in seq(floor(min(d$depth) / 500) * 500, max(d$depth), by = 500)) {
  s <- d[d$depth >= w0 & d$depth < w0 + 500, ]
  if (nrow(s) < 100) next
  top <- names(sort(table(s$rpm_bin), decreasing = TRUE))[1]; s <- s[s$rpm_bin == top, ]
  if (nrow(s) < 80) next
  e <- residuals(lm(rop ~ wob, data = s))
  ar <- tryCatch(arima(e, order = c(1, 0, 0), include.mean = FALSE), error = function(z) NULL)
  if (is.null(ar)) next
  u <- as.numeric(residuals(ar)); u <- u[is.finite(u)]
  r1_before <- acf(e, lag.max = 1, plot = FALSE)$acf[2]; r1_after <- acf(u, lag.max = 1, plot = FALSE)$acf[2]
  z <- (u - mean(u)) / sd(u); innov <- c(innov, z)
  sc <- std_cum(cmom(z, 6))
  win_rows[[length(win_rows) + 1]] <- data.frame(window_ft = sprintf("%d-%d", w0, w0 + 500), rpm = as.numeric(top), n = length(z),
    phi1 = round(coef(ar)[1], 2), acf1_before = round(r1_before, 2), acf1_after = round(r1_after, 2),
    gamma3 = round(sc["g3"], 2), gamma4 = round(sc["g4"], 1), gamma6 = round(sc["g6"], 0), row.names = NULL)
}
W <- do.call(rbind, win_rows); print(W, row.names = FALSE)
a <- cmom(innov, 6); sc <- std_cum(a)
q <- quantile(innov, c(.25, .75)); iqr <- diff(q); kp <- innov > q[1] - 3 * iqr & innov < q[2] + 3 * iqr
a_tk <- cmom(innov[kp], 6); sc_tk <- std_cum(a_tk)
cat(sprintf("\npooled innovations n=%d: gamma3=%.2f gamma4=%.1f gamma6=%.0f  1/g2=%.2f 1/g3=%.2f | Tukey-fenced (%.1f%% dropped): gamma3=%.2f gamma4=%.1f gamma6=%.0f 1/g2=%.2f 1/g3=%.2f\n",
            length(innov), sc["g3"], sc["g4"], sc["g6"], 1 / g_of(a, 2), 1 / g_of(a, 3), 100 * mean(!kp), sc_tk["g3"], sc_tk["g4"], sc_tk["g6"], 1 / g_of(a_tk, 2), 1 / g_of(a_tk, 3)))
law <- data.frame(law = c("pooled", "tukey_fenced"), n = c(length(innov), sum(kp)),
                  gamma3 = c(sc["g3"], sc_tk["g3"]), gamma4 = c(sc["g4"], sc_tk["g4"]), gamma6 = c(sc["g6"], sc_tk["g6"]),
                  inv_g2 = c(1 / g_of(a, 2), 1 / g_of(a_tk, 2)), inv_g3 = c(1 / g_of(a, 3), 1 / g_of(a_tk, 3)), row.names = NULL)

# ---- calibrated Monte Carlo: errors resampled from the pooled empirical law ----
ests <- list(
  ols  = function(y, x, X) qr.coef(qr(X), y)[2],
  pmm2 = function(y, x, X) pmm_reg(y, X, 2)[2],
  pmm3 = function(y, x, X) pmm_reg(y, X, 3)[2],
  sls  = function(y, x, X) sls_fit(y, x),
  gmm3 = function(y, x, X) gmm_fit(y, x, 3))
run_emp <- function(n, pool, M, tag) {
  set.seed(20260915L + n)
  out <- matrix(NA_real_, M, length(ests), dimnames = list(NULL, names(ests)))
  for (m in seq_len(M)) {
    x <- runif(n, 0, 5); e <- sample(pool, n, replace = TRUE); y <- BETA[1] + BETA[2] * x + e; X <- cbind(1, x)
    for (nm in names(ests)) out[m, nm] <- tryCatch(ests[[nm]](y, x, X), error = function(z) NA_real_)
  }
  mse <- apply(out, 2, function(v) mean((v - BETA[2])^2, na.rm = TRUE))
  data.frame(law = tag, n = n, M = M, est = names(mse), RE = round(mse["ols"] / mse, 3),
             se_RE = round(as.numeric(re_boot_se(out, "ols", BETA[2])), 3),
             conv = round(apply(out, 2, function(v) mean(!is.na(v))), 3), row.names = NULL)
}
cells <- expand.grid(n = c(100L, 250L, 1000L), law = c("pooled", "tukey_fenced"), stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(cells)), function(i) run_emp(cells$n[i], if (cells$law[i] == "pooled") innov else innov[kp], M, cells$law[i]), mc.cores = NCORES)
tab <- do.call(rbind, res); print(tab, row.names = FALSE)
write.csv(W, paste0(OUT, "_windows.csv"), row.names = FALSE); write.csv(law, paste0(OUT, "_law.csv"), row.names = FALSE); write.csv(tab, paste0(OUT, "_mc.csv"), row.names = FALSE)
cat("\nwrote", paste0(OUT, "_{windows,law,mc}.csv"), "\n")
