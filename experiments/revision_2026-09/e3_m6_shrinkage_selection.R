#!/usr/bin/env Rscript
# E3 — Reviewer 2, point 5 (and Reviewer 1, point 12): (a) direction-specific stabilisation of the
# degree-three plug-in along the m6 coordinate, against the scalar Tikhonov ridge the submitted
# paper reports failing and against the oracle-h ceiling; (b) a data-driven S in {2,3} selection
# rule (bootstrap pretest on the estimated reserve 1/g3_hat - 1/g2_hat).
# All estimators use the same Newton solver on the degree-S normal system (common.R::pmm_reg),
# so the comparison isolates the coefficient vector h.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "common.R"))
args <- commandArgs(trailingOnly = TRUE)
M  <- if (length(args) >= 1) as.integer(args[1]) else 1000L
NS <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(50L, 100L, 200L, 500L, 1000L)
B_BOOT <- 200L
OUT <- Sys.getenv("OUT", "experiments/revision_2026-09/e3_m6_shrinkage_selection.csv")
ERRS <- c("chisq3", "gamma2", "unif", "gauss")
orc_alpha <- local({ set.seed(3); lapply(setNames(ERRS, ERRS), function(tp) cmom(gen_err(4e6, tp), 6)) })

# --- coefficient-vector variants (S = 3) ---
h_plain  <- function(alpha, S) { r <- Fb(alpha, S); solve(r$F, r$b) }
h_ridge_scalar <- function(alpha, S, lam0 = 0.1) { r <- Fb(alpha, S); lam <- lam0 * mean(diag(r$F))
  solve(r$F + lam * diag(S), r$b) }
h_ridge_m6 <- function(alpha, S, lam = 0.5) {           # penalise only the (3,3) coordinate = m6 direction
  r <- Fb(alpha, S); P <- diag(0, S); P[S, S] <- lam * r$F[S, S]; solve(r$F + P, r$b) }
m6_closure <- function(alpha) 15 * alpha[4] * alpha[2] + 10 * alpha[3]^2 - 30 * alpha[2]^3   # kappa6 = 0 value
h_shrink_m6 <- function(alpha, S, e) {                  # James-Stein-type shrinkage of m6_hat toward the kappa6=0 closure
  v <- var((e - mean(e))^6) / length(e)                 # estimated Var(m6_hat)
  tgt <- m6_closure(alpha); w <- v / (v + (alpha[6] - tgt)^2)
  a <- alpha; a[6] <- (1 - w) * alpha[6] + w * tgt
  r <- Fb(a, S); solve(r$F, r$b) }

# estimated reserve and its bootstrap sd from OLS residuals
reserve_pretest <- function(e, B = B_BOOT) {
  est <- function(r) { a <- cmom(r, 6); 1 / g_of(a, 3) - 1 / g_of(a, 2) }
  d0 <- est(e); n <- length(e)
  bs <- replicate(B, est(sample(e, n, replace = TRUE)))
  c(d = d0, sd = sd(bs, na.rm = TRUE))
}

make_ests <- function(etype) {
  a_true <- orc_alpha[[etype]]
  list(
    ols        = function(y, x, X) qr.coef(qr(X), y)[2],
    pmm2       = function(y, x, X) pmm_reg(y, X, 2)[2],
    pmm3       = function(y, x, X) pmm_reg(y, X, 3)[2],
    pmm3_oracle_h = function(y, x, X) pmm_reg(y, X, 3, hfun = function(alpha, S) h_plain(a_true, S))[2],
    pmm3_ridge_scalar = function(y, x, X) pmm_reg(y, X, 3, hfun = h_ridge_scalar)[2],
    pmm3_ridge_m6     = function(y, x, X) pmm_reg(y, X, 3, hfun = h_ridge_m6)[2],
    pmm3_shrink_m6    = function(y, x, X) { e0 <- residuals(lm.fit(X, y))
      pmm_reg(y, X, 3, hfun = function(alpha, S) h_shrink_m6(alpha, S, e0))[2] },
    pmm_select = function(y, x, X) { e0 <- residuals(lm.fit(X, y)); pt <- reserve_pretest(e0)
      S <- if (is.finite(pt["d"]) && is.finite(pt["sd"]) && pt["d"] > 2 * pt["sd"]) 3 else 2
      pmm_reg(y, X, S)[2] })
}

cells <- expand.grid(n = NS, err = ERRS, stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(cells)), function(i) {
  etype <- cells$err[i]; r <- run_cell(cells$n[i], etype, M, make_ests(etype))
  # selection frequency: recompute the pretest decision on the same seeds is costly; report via a side pass
  set.seed(20260915L + cells$n[i] * 7L + sum(utf8ToInt(etype)))
  sel3 <- mean(replicate(min(M, 300L), {
    x <- runif(cells$n[i], 0, 5); y <- BETA[1] + BETA[2] * x + gen_err(cells$n[i], etype)
    pt <- reserve_pretest(residuals(lm.fit(cbind(1, x), y))); is.finite(pt["d"]) && pt["d"] > 2 * pt["sd"] }))
  a <- orc_alpha[[etype]]
  data.frame(n = r$n, err = etype, M = M, est = names(r$RE), RE = round(as.numeric(r$RE), 3),
             se_RE = round(as.numeric(r$se_RE), 3),
             bias = round(as.numeric(r$bias), 4), conv = round(as.numeric(r$conv), 3),
             inv_g2 = round(1 / g_of(a, 2), 3), inv_g3 = round(1 / g_of(a, 3), 3),
             sd_g6hat = round(r$sd_g6hat, 2), frac_select_S3 = round(sel3, 3), row.names = NULL)
}, mc.cores = NCORES)
tab <- do.call(rbind, res)
print(tab, row.names = FALSE)
write.csv(tab, OUT, row.names = FALSE); cat("\nwrote", OUT, "\n")
