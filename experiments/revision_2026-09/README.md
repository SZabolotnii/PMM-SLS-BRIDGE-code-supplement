# Revision experiments — AISM-D-26-00101 (referee reports of 2026-09-15)

R 4.5.3, EstemPMM 0.5.0, gmm, lmtest. All scripts `source()` `common.R` and are run from the track root:

```
Rscript experiments/revision_2026-09/e1_gmm3_competitor.R 2000
Rscript experiments/revision_2026-09/e2_feasible_sweep.R 2000
Rscript experiments/revision_2026-09/e3_m6_shrinkage_selection.R 1000
Rscript experiments/revision_2026-09/e4_real_data.R 2000 2000
```

Design shared by E1–E3: y = 2 + 1.5 x + e, x ~ U(0,5), estimand = slope, RE = MSE(OLS)/MSE(estimator), common random numbers within a cell, seed 20260915 + 7n + hash(law). The CSVs committed here are the runs quoted in the response to the reviewers (`AutoSci/wiki/outputs/rebuttal-pmm-sls-bridge.txt`); logs in `logs/`.

| file | answers | content |
|---|---|---|
| `e1_gmm3_competitor.R` → `e1_gmm3_competitor.csv` | R2-2, R1-13 | OLS, PMM2 (EstemPMM), PMM3 = general degree-3 plug-in (`common.R::pmm_reg`, full 3×3 body), `pmm3_sym_estem` = EstemPMM symmetric routine, SLS (feasible optimal weight), GMM2 (4 conditions), GMM3 (6 conditions: + e³−μ₃, x(e³−μ₃)); χ²(3), Gamma(2,1), uniform, Gaussian; n = 50…1000; M = 2000; cor and paired difference PMM3–GMM3 |
| `e2_feasible_sweep.R` → `e2_feasible_sweep.csv` | R1-12, R1-M6 | feasible PMM2 / PMM3 (general) vs OLS on Gamma(1,2,4,8), lognormal(0,0.5), uniform, Beta(2,2), t₁₀, t₇, t₅, Gaussian; n = 50…2000; M = 2000; asymptotic 1/g₂, 1/g₃ from 4·10⁶ draws; sd(γ̂₆) per cell |
| `e3_m6_shrinkage_selection.R` → `e3_m6_shrinkage_selection.csv` | R2-5, R1-12 | same Newton solver for all: plain plug-in, population-h, scalar ridge (λ₀ = 0.1), m₆-only ridge (λ = 0.5 on F₃₃), κ₆-closure James–Stein shrinkage of m̂₆, and the pretest-selected S ∈ {2,3} (S = 3 iff 1/ĝ₃ − 1/ĝ₂ > 2 × bootstrap sd, B = 200); frac_select_S3 from a 300-replication side pass; M = 1000 |
| `e4_real_data.R` → `e4_real_data_summary.csv`, `e4_real_data_calibrated.csv` | R2-4, R1-12 | `datasets::cars` (n = 50) and `datasets::faithful` (n = 272): residual cumulants, Breusch–Pagan p, slopes of OLS / PMM2 / PMM3 / EstemPMM-PMM2 / SLS with paired case-bootstrap SE (B = 2000); residual-calibrated MC at n_data and n = 1000 (M = 2000) |

| `e5_forge_calibrated.R` → `e5_forge_calibrated_{windows,law,mc}.csv` | R2-4, R1-12 (author's request for a portfolio data set) | Utah FORGE well 58-32 processed 1-ft Pason log (lake slug `forge-geothermal-drilling`, CC BY 4.0) used as an **empirical error law**, not as a regression sample: per 500-ft window on the dominant RPM plateau, OLS of ROP on WOB, AR(1) prewhitening, standardized innovations pooled (n = 3266); pooled and Tukey-fenced laws; calibrated MC with OLS / PMM2 / PMM3 / SLS / GMM3 at n = 100, 250, 1000, M = 2000 |

Three facts a reader of the CSVs must know:

1. `EstemPMM::lm_pmm3` is the **symmetric** degree-3 estimator (even-moment body). It is correct on the uniform design of the submitted paper and wrong on skewed laws; the general degree-3 estimator used here is `common.R::pmm_reg(y, X, 3)`.
2. On strongly skewed laws the finite-sample RE lies **above** the exact asymptotic constant and converges from above (exact constants from analytic cumulants: χ²(3) 1/g₃ = 2.486, Gamma(2,1) 2.167, Gamma(1) 3.000, uniform 3.333).
3. Every RE column has a companion standard-error column (`se_RE`, `se_pmm2`/`se_pmm3`, `se.*`): a paired bootstrap over Monte-Carlo replications (`common.R::re_boot_se`, B = 500, seed 1), the right uncertainty for a ratio of mean squared errors computed on common random numbers. The SE columns were added on 2026-09-15 by re-running every script; the seeds are deterministic and the RE values reproduced the first run exactly.

The manuscript tables (main text Tables 2–7, Supplement Tables S7–S13) are generated from these CSVs by `make_tables.py`, which writes LaTeX table bodies to `tables_tex/` (not versioned); the bodies are pasted into `body_aism.tex` / `supplement_aism.tex` (values rounded to two decimals with Python `format`, so 1.295 prints as 1.29).
