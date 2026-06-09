#!/usr/bin/env Rscript
# Figures for the PMM-SLS paper. Self-contained: the pilot Monte-Carlo summaries
# (manuscript Tables tab:h1, tab:h2, tab:gauss; M=500) are embedded below, so the
# figures regenerate with no external data file. Output PDFs go to this script's
# own directory.  Re-run:  Rscript figures/make_figures.R

# ---- output dir = this script's directory (fallback: figures/) ----
.args <- commandArgs(trailingOnly = FALSE)
.sf <- sub("^--file=", "", .args[grep("^--file=", .args)])
od <- if (length(.sf)) dirname(normalizePath(.sf)) else "figures"
dir.create(od, showWarnings = FALSE, recursive = TRUE)

# ---- pilot summaries (from the manuscript tables) ----
mk <- function(est, err, n, RE, cor = NA, th = NA)
  data.frame(est = est, err = err, n = n, RE_vs_OLS = RE,
             cor_p2_sls = cor, RE_theory = th)
d <- rbind(
  # H1 chi^2(3): OLS/PMM2/SLS/GMM; per-dataset cor on SLS; design-invariant 1/g2 = 1.80
  mk("ols", "chisq3", c(100,200,500,1000), c(1,1,1,1)),
  mk("pmm2","chisq3", c(100,200,500,1000), c(1.871,1.884,1.871,1.828), th = 1.80),
  mk("sls", "chisq3", c(100,200,500,1000), c(1.859,1.875,1.864,1.824),
     cor = c(0.9959,0.9984,0.9994,0.9997), th = 1.80),
  mk("gmm", "chisq3", c(100,200,500,1000), c(1.812,1.859,1.871,1.831)),
  # H1 Gamma(2,1): 1/g2 = 1.667
  mk("ols", "gamma2", c(100,200,500,1000), c(1,1,1,1)),
  mk("pmm2","gamma2", c(100,200,500,1000), c(1.708,1.735,1.726,1.684), th = 1.667),
  mk("sls", "gamma2", c(100,200,500,1000), c(1.697,1.725,1.719,1.683),
     cor = c(0.9967,0.9985,0.9995,0.9997), th = 1.667),
  mk("gmm", "gamma2", c(100,200,500,1000), c(1.669,1.727,1.744,1.693)),
  # H2 Uniform (symmetric platykurtic): OLS/SLS/GMM/PMM3
  mk("ols", "unif", c(50,100,200,500), c(1,1,1,1)),
  mk("sls", "unif", c(50,100,200,500), c(0.910,0.955,0.990,1.002)),
  mk("gmm", "unif", c(50,100,200,500), c(0.951,0.985,1.002,1.006)),
  mk("pmm3","unif", c(50,100,200,500), c(2.065,2.953,2.872,3.159)),
  # Gaussian control: OLS/PMM2/SLS; cor on SLS
  mk("ols", "gauss", c(50,100,200,500), c(1,1,1,1)),
  mk("pmm2","gauss", c(50,100,200,500), c(0.931,0.991,0.989,0.983)),
  mk("sls", "gauss", c(50,100,200,500), c(0.896,0.982,0.986,0.983),
     cor = c(0.9958,0.9990,0.9999,1.0000))
)

# ---- Figure 1: H1 asymptotic equivalence (cor -> 1; RE(PMM2) ~ RE(SLS)) ----
pdf(file.path(od, "fig1_h1_equivalence.pdf"), width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
sl <- d[d$est == "sls" & d$err %in% c("chisq3", "gamma2"), ]
h1 <- d[d$err %in% c("chisq3", "gamma2"), ]
plot(NA, xlim = range(h1$n), ylim = c(0.985, 1.0), log = "x",
     xlab = "n (log)", ylab = expression(cor(hat(beta)[PMM2], hat(beta)[SLS])),
     main = "(a) Per-dataset correlation")
for (e in c("chisq3", "gamma2")) {
  s <- sl[sl$err == e, ]; s <- s[order(s$n), ]
  lines(s$n, s$cor_p2_sls, type = "b", pch = if (e=="chisq3") 19 else 17,
        lty = if (e=="chisq3") 1 else 2)
}
abline(h = 1, col = "grey60", lty = 3)
legend("bottomright", c(expression(chi^2*(3)), "Gamma(2)"), pch = c(19,17), lty = c(1,2), bty = "n")
plot(NA, xlim = range(h1$n), ylim = c(0.9, 2.1), log = "x",
     xlab = "n (log)", ylab = "RE vs OLS", main = "(b) Efficiency: PMM2 vs SLS")
cols <- c(chisq3 = "black", gamma2 = "darkblue")
for (e in c("chisq3", "gamma2")) {
  p2 <- d[d$est=="pmm2" & d$err==e, ]; p2 <- p2[order(p2$n), ]
  ss <- d[d$est=="sls"  & d$err==e, ]; ss <- ss[order(ss$n), ]
  lines(p2$n, p2$RE_vs_OLS, type="b", pch=19, col=cols[e])
  lines(ss$n, ss$RE_vs_OLS, type="b", pch=1, col=cols[e], lty=2)
  abline(h = unique(p2$RE_theory), col = cols[e], lty = 3)
}
legend("right", c("PMM2 (filled)", "SLS (open)", "1/g2 (dotted)"), bty="n",
       pch = c(19,1,NA), lty = c(1,2,3))
dev.off()

# ---- Figure 2: H2 reserve (RE bars on symmetric platykurtic Uniform) ----
pdf(file.path(od, "fig2_h2_reserve.pdf"), width = 7, height = 4.2)
par(mar = c(4, 4.2, 2.2, 1))
u <- d[d$err == "unif", ]
ns <- sort(unique(u$n)); methods <- c("ols","sls","gmm","pmm3")
mat <- sapply(methods, function(m) sapply(ns, function(nn)
  { v <- u$RE_vs_OLS[u$n==nn & u$est==m]; if (length(v)) v else NA }))
mat <- t(mat)
barplot(mat, beside = TRUE, names.arg = ns, ylim = c(0, 3.5),
        col = c("grey80","steelblue","seagreen","firebrick"),
        xlab = "n", ylab = "RE vs OLS",
        main = "(H2) Symmetric platykurtic errors: PMM3 reserve")
abline(h = 1, col = "grey40", lty = 2)
legend("topleft", c("OLS","SLS","GMM","PMM3"),
       fill = c("grey80","steelblue","seagreen","firebrick"), bty = "n", ncol = 2)
dev.off()

# ---- Figure 3: Gaussian control (no efficiency loss) ----
pdf(file.path(od, "fig3_gaussian_control.pdf"), width = 6, height = 4)
par(mar = c(4, 4.2, 2.2, 1))
g <- d[d$err == "gauss", ]
ns <- sort(unique(g$n)); mm <- c("pmm2","sls")
plot(NA, xlim = range(g$n), ylim = c(0.9, 1.05), log = "x",
     xlab = "n (log)", ylab = "RE vs OLS", main = "(Control) Gaussian errors")
for (i in seq_along(mm)) { s <- g[g$est==mm[i], ]; s <- s[order(s$n), ]
  lines(s$n, s$RE_vs_OLS, type="b", pch=18+i) }
abline(h = 1, col = "grey50", lty = 2)
legend("bottomright", c("PMM2","SLS"), pch = c(19,20), bty = "n")
dev.off()

cat("wrote fig1/fig2/fig3 to", od, "\n")
