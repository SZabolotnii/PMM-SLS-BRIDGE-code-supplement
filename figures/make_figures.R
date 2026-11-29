#!/usr/bin/env Rscript
# Figures for the PMM-SLS paper, drawn from the CSVs of the scripts that generate Supplement
# Tables S2, S5 and S6 (round-2 revision, AISM-D-26-00101R1, Reviewer 1 minor 6; until then the
# summaries were typed into this file):
#   experiments/h1_table_results.csv      <- experiments/h1_table.R         (Table S2, M = 4000)
#   experiments/pilot_pmm_sls_results.csv <- experiments/pilot_pmm_sls.R    (Tables S5-S6, M = 500)
# Run from the repository root:  Rscript figures/make_figures.R
# Output PDFs go to this script's own directory.

# ---- output dir = this script's directory (fallback: figures/) ----
.args <- commandArgs(trailingOnly = FALSE)
.sf <- sub("^--file=", "", .args[grep("^--file=", .args)])
od <- if (length(.sf)) dirname(normalizePath(.sf)) else "figures"
dir.create(od, showWarnings = FALSE, recursive = TRUE)
ex <- file.path(dirname(od), "experiments")

# ---- pilot summaries, read from the generators' CSVs ----
mk <- function(est, err, n, RE, cor = NA, th = NA)
  data.frame(est = est, err = err, n = n, RE_vs_OLS = RE,
             cor_p2_sls = cor, RE_theory = th)
h1 <- read.csv(file.path(ex, "h1_table_results.csv"))
pl <- read.csv(file.path(ex, "pilot_pmm_sls_results.csv"))
pl <- pl[pl$n <= 500, ]                       # Tables S5-S6 show n = 50..500
d <- do.call(rbind, c(
  lapply(split(h1, h1$err), function(h) rbind(
    mk("ols",  h$err, h$n, 1),
    mk("pmm2", h$err, h$n, h$RE_pmm2, th = h$inv_g2),
    mk("sls",  h$err, h$n, h$RE_sls, cor = h$cor_p2_sls, th = h$inv_g2),
    mk("gmm",  h$err, h$n, h$RE_gmm))),
  list(with(pl[pl$err %in% c("unif", "gauss"), ],
            mk(est, err, n, RE_vs_OLS,
               cor = ifelse(est == "sls" & err == "gauss", cor_p2_sls, NA))))
))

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

# ---- embed fonts: R's pdf() references Helvetica/Symbol without embedding them, and a
# journal portal rejects a PDF with unembedded fonts (submission gate G4). Needs Ghostscript. ----
for (f in c("fig1_h1_equivalence.pdf", "fig2_h2_reserve.pdf", "fig3_gaussian_control.pdf")) {
  p <- file.path(od, f)
  embedFonts(p, outfile = p, options = "-dPDFSETTINGS=/prepress")
}

cat("wrote fig1/fig2/fig3 to", od, "\n")
