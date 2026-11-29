#!/usr/bin/env Rscript
# E3b — Reviewer 1, round 2, Major Comment 9 (AISM-D-26-00101R1, report of 2026-11-26).
# Diagnose the kappa6-closure shrinkage variant of E3 (pmm3_shrink_m6): does the shrunk sixth
# moment leave F3 positive definite, does the Newton solver actually converge, and how much of
# the reported RE loss is numerical failure of this implementation rather than a statistical cost
# of regularization. A safeguarded variant is run alongside.
#
# Replays E3 exactly: same common.R, same seeds, same estimator list in the same order (the
# pretest in pmm_select consumes the RNG, so the order matters for the draws of later
# replications). Diagnostic estimators consume no random numbers and are appended at the end.
#
# Run from the track root:
#   Rscript experiments/revision_2026-11/e3b_shrink_diagnostics.R 1000
# Writes experiments/revision_2026-11/e3b_shrink_diagnostics.csv (cell summaries).
this_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
source(file.path(this_dir, "..", "revision_2026-09", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
M  <- if (length(args) >= 1) as.integer(args[1]) else 1000L
NS <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(50L, 100L, 200L, 500L, 1000L)
ERRS <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("chisq3", "gamma2", "unif", "gauss")
B_BOOT <- 200L
OUT <- Sys.getenv("OUT", file.path(this_dir, "e3b_shrink_diagnostics.csv"))
TOL <- 1e-10                                     # the tolerance pmm_reg uses

# ---- verbatim from e3_m6_shrinkage_selection.R (needed to replay the RNG stream) ----
orc_alpha <- local({ set.seed(3); lapply(setNames(c("chisq3", "gamma2", "unif", "gauss"),
  c("chisq3", "gamma2", "unif", "gauss")), function(tp) cmom(gen_err(4e6, tp), 6)) })
h_plain  <- function(alpha, S) { r <- Fb(alpha, S); solve(r$F, r$b) }
h_ridge_scalar <- function(alpha, S, lam0 = 0.1) { r <- Fb(alpha, S); lam <- lam0 * mean(diag(r$F))
  solve(r$F + lam * diag(S), r$b) }
h_ridge_m6 <- function(alpha, S, lam = 0.5) {
  r <- Fb(alpha, S); P <- diag(0, S); P[S, S] <- lam * r$F[S, S]; solve(r$F + P, r$b) }
m6_closure <- function(alpha) 15 * alpha[4] * alpha[2] + 10 * alpha[3]^2 - 30 * alpha[2]^3
shrunk_alpha <- function(alpha, e) {
  v <- var((e - mean(e))^6) / length(e)
  tgt <- m6_closure(alpha); w <- v / (v + (alpha[6] - tgt)^2)
  a <- alpha; a[6] <- (1 - w) * alpha[6] + w * tgt
  list(a = a, w = w) }
h_shrink_m6 <- function(alpha, S, e) { r <- Fb(shrunk_alpha(alpha, e)$a, S); solve(r$F, r$b) }
reserve_pretest <- function(e, B = B_BOOT) {
  est <- function(r) { a <- cmom(r, 6); 1 / g_of(a, 3) - 1 / g_of(a, 2) }
  d0 <- est(e); n <- length(e)
  bs <- replicate(B, est(sample(e, n, replace = TRUE)))
  c(d = d0, sd = sd(bs, na.rm = TRUE)) }

# ---- pmm_reg with diagnostics: identical iterations, but reports what happened ----
# conv = every outer pass ended with a Newton step below TOL (pmm_reg itself never checks this).
pmm_reg_diag <- function(y, X, S, hfun) {
  beta <- qr.coef(qr(X), y); conv <- TRUE; last <- NA_real_; minev <- Inf
  for (it in 1:3) {
    e <- as.numeric(y - X %*% beta); alpha <- cmom(e, 2 * S)
    hf <- tryCatch(hfun(alpha, S), error = function(z) NULL)
    if (is.null(hf)) return(list(beta = NA_real_, conv = FALSE, last = NA_real_, minev = NA_real_))
    h <- as.numeric(hf$h); minev <- min(minev, hf$minev)
    if (any(!is.finite(h))) return(list(beta = NA_real_, conv = FALSE, last = NA_real_, minev = minev))
    pass_conv <- FALSE
    for (t in 1:25) {
      e <- as.numeric(y - X %*% beta)
      psi  <- rowSums(sapply(1:S, function(k) h[k] * (e^k - alpha[k])))
      dpsi <- rowSums(sapply(1:S, function(k) h[k] * k * e^(k - 1)))
      G <- crossprod(X, psi); J <- -crossprod(X * dpsi, X)
      step <- tryCatch(solve(J, G), error = function(z) NULL)
      if (is.null(step) || any(!is.finite(step)))
        return(list(beta = NA_real_, conv = FALSE, last = NA_real_, minev = minev))
      beta <- beta - step; last <- max(abs(step))
      if (last < TOL) { pass_conv <- TRUE; break }
    }
    conv <- conv && pass_conv
  }
  list(beta = as.numeric(beta)[2], conv = conv, last = last, minev = minev)
}
F_min_ev <- function(a, S) min(eigen(Fb(a, S)$F, symmetric = TRUE, only.values = TRUE)$values)

# coefficient rules returning h and the smallest eigenvalue of the body actually inverted
hr_plain  <- function(alpha, S) list(h = h_plain(alpha, S), minev = F_min_ev(alpha, S))
hr_shrink <- function(e0) function(alpha, S) { a <- shrunk_alpha(alpha, e0)$a
  r <- Fb(a, S); list(h = solve(r$F, r$b), minev = F_min_ev(a, S)) }
# safeguard: keep the shrunk m6 only while the shrunk body stays positive definite, else use the
# plain plug-in body (whose minimum eigenvalue is also reported)
hr_shrink_safe <- function(e0) function(alpha, S) { a <- shrunk_alpha(alpha, e0)$a
  if (F_min_ev(a, S) > 0) { r <- Fb(a, S); list(h = solve(r$F, r$b), minev = F_min_ev(a, S)) }
  else hr_plain(alpha, S) }

make_ests <- function(etype, rec) {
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
      rec$sel <- c(rec$sel, S)                     # records the decision; consumes no RNG
      pmm_reg(y, X, S)[2] },
    # ---- diagnostics (no RNG) ----
    d_pmm3 = function(y, x, X) { r <- pmm_reg_diag(y, X, 3, hr_plain); rec$push("pmm3", r); r$beta },
    d_shrink = function(y, x, X) { e0 <- residuals(lm.fit(X, y))
      r <- pmm_reg_diag(y, X, 3, hr_shrink(e0)); rec$push("shrink", r); r$beta },
    # guarded estimator: PD guard on the shrunk body (hr_shrink_safe), and if Newton does not
    # converge, the plain plug-in estimate instead; `conv` records whether the shrunk solve itself
    # converged, so n_notconv for this row counts the solver fallbacks
    d_shrink_safe = function(y, x, X) { e0 <- residuals(lm.fit(X, y))
      r <- pmm_reg_diag(y, X, 3, hr_shrink_safe(e0)); rec$push("shrink_safe", r)
      if (r$conv && is.finite(r$beta)) r$beta else pmm_reg_diag(y, X, 3, hr_plain)$beta })
}
recorder <- function() { env <- new.env(); env$rows <- list(); env$sel <- integer(0)
  env$push <- function(nm, r) env$rows[[length(env$rows) + 1L]] <<- data.frame(
    est = nm, conv = r$conv, last = r$last, minev = r$minev)
  env }

cells <- expand.grid(n = NS, err = ERRS, stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(cells)), function(i) {
  etype <- cells$err[i]; n <- cells$n[i]; rec <- recorder()
  r <- run_cell(n, etype, M, make_ests(etype, rec))
  d <- do.call(rbind, rec$rows)
  dr <- r$draws; sq <- (dr - BETA[2])^2
  summ <- function(col, dname) {
    dd <- d[d$est == dname, ]; ok <- dd$conv & is.finite(dr[, col])
    v <- sq[, col]
    data.frame(n = n, err = etype, M = M, est = col,
      RE = mean(sq[, "ols"], na.rm = TRUE) / mean(v, na.rm = TRUE),
      se_RE = re_boot_se(dr[, c("ols", col)], "ols", BETA[2])[col],
      RE_conv_only = mean(sq[ok, "ols"]) / mean(v[ok]),
      n_nonPD = sum(dd$minev <= 0, na.rm = TRUE),
      n_notconv = sum(!dd$conv), n_NA = sum(!is.finite(dr[, col])),
      # share of the estimator's total squared error carried by its 1% worst replications
      top1pct_share = { s <- sort(v, decreasing = TRUE); sum(s[seq_len(ceiling(M / 100))]) / sum(s, na.rm = TRUE) })
  }
  out <- rbind(summ("d_pmm3", "pmm3"), summ("d_shrink", "shrink"), summ("d_shrink_safe", "shrink_safe"))
  # E3's own column, to check the replay
  out$RE_E3_col <- c(r$RE["pmm3"], r$RE["pmm3_shrink_m6"], NA)
  out$same_as_E3 <- c(isTRUE(all.equal(dr[, "d_pmm3"], dr[, "pmm3"])),
                      isTRUE(all.equal(dr[, "d_shrink"], dr[, "pmm3_shrink_m6"])), NA)
  # ---- Reviewer 1, Comment 7: the pretest rule on the same M replications as its MSE ----
  # p3 = share of replications with S = 3 (binomial SE); paired MSE difference of the
  # selected estimator against PMM2, scaled by MSE(OLS), with its Monte Carlo SE.
  p3 <- mean(rec$sel == 3)
  dlt <- (sq[, "pmm_select"] - sq[, "pmm2"]) / mean(sq[, "ols"])
  sel <- data.frame(n = n, err = etype, M = M, M_sel = length(rec$sel), p3 = p3,
    se_p3 = sqrt(p3 * (1 - p3) / length(rec$sel)),
    RE_pmm2 = r$RE["pmm2"], RE_select = r$RE["pmm_select"], RE_pmm3 = r$RE["pmm3"],
    dmse_select_minus_pmm2 = mean(dlt), se_dmse = sd(dlt) / sqrt(M),
    z_dmse = mean(dlt) / (sd(dlt) / sqrt(M)), row.names = NULL)
  list(diag = out, sel = sel)
}, mc.cores = NCORES)
tab <- do.call(rbind, lapply(res, `[[`, "diag"))
stab <- do.call(rbind, lapply(res, `[[`, "sel"))
snum <- vapply(stab, is.numeric, logical(1)); stab[snum] <- lapply(stab[snum], function(v) signif(v, 4))
print(stab, row.names = FALSE)
OUT_SEL <- Sys.getenv("OUT_SEL", file.path(this_dir, "e3b_select.csv"))
write.csv(stab, OUT_SEL, row.names = FALSE); cat("\nwrote", OUT_SEL, "\n")
num <- vapply(tab, is.numeric, logical(1)); tab[num] <- lapply(tab[num], function(v) round(v, 3))
print(tab, row.names = FALSE)
write.csv(tab, OUT, row.names = FALSE); cat("\nwrote", OUT, "\n")
