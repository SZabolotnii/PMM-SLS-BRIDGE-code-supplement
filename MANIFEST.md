# Artifact Manifest

This manifest maps the manuscript evidence to the supplement files.

## Formal Claims

| manuscript claim | supplement artifact |
|---|---|
| PMM degree-two coefficient has equivalent standardized and central-moment forms | `lean/PmmSls.lean`; buildable copy in `lean/pmmsls/` |
| Bound `g2 <= 1` and boundary `g2 = 1` iff the third central moment vanishes | `lean/PmmSls.lean`; `lean/pmmsls/` |
| Design-invariant slope efficiency cancellations for Corollary 1 | `lean/PmmSls.lean`; `lean/pmmsls/` |
| General degree-three numerator/denominator and symmetric reduction | `lean/PmmSls.lean`; `lean/pmmsls/` |

## Monte Carlo Claims (original submission; Supplement Tables S2-S6, Figures)

| manuscript item | supplement artifact |
|---|---|
| Table S2, Figure 1: PMM2-SLS equivalence pilot, M = 4000 | `experiments/h1_table.R`; `experiments/h1_table_results.csv` |
| Tables S5-S6, Figures S1-S2: symmetric pilot and Gaussian control, M = 500 | `experiments/pilot_pmm_sls.R`; `experiments/pilot_pmm_sls_results.csv` |
| Tables S3-S4: oracle location and degree-three reserve, M = 10000 | `experiments/asym_s3_mc.R`; `experiments/asym_s3_mc_results.csv`; `results/asym_s3_mc_results.csv` |
| Table S12: heteroskedastic boundary; unconditional PMM2 vs OLS, feasible WLS, oracle WLS | `experiments/hetero_mc.R`; `experiments/hetero_mc.csv`; `results/hetero_mc.csv` |
| Feasible versus oracle degree-three pilot | `experiments/feasible_vs_oracle_s3.R`; `experiments/feasible_s3.csv`; `results/feasible_s3.csv` |

## Revision Monte Carlo Claims (main-text Tables 2-6, Supplement Tables S7-S11, S13-S14)

All scripts below share `experiments/revision_2026-09/common.R` (`run_cell`, paired-bootstrap `re_boot_se`, B=500, seed=1). `experiments/revision_2026-09/make_tables.py` renders every generated LaTeX table body from the committed CSVs, and `verify_tables.py` checks all 199 rows against the typeset bodies frozen in `expected_tables/`.

| manuscript item | supplement artifact |
|---|---|
| Tables 2-3, S7: PMM2/SLS/GMM2/PMM3/GMM3 relative efficiency vs. GMM3 competitor | `experiments/revision_2026-09/e1_gmm3_competitor.R`; `e1_gmm3_competitor.csv` |
| Table 4, S8-S9: feasible PMM2/PMM3 sweep across n and error laws | `experiments/revision_2026-09/e2_feasible_sweep.R`; `e2_feasible_sweep.csv` |
| Exact population constants in Tables 2, 4, S7-S9 | `experiments/revision_2026-11/analytic_constants.py`; `analytic_constants.csv` |
| Tables S10-S11: stabilized plug-ins, kappa6-shrinkage diagnostics and guarded variant, pretest selection | `experiments/revision_2026-09/e3_m6_shrinkage_selection.R`; `e3_m6_shrinkage_selection.csv`; `experiments/revision_2026-11/e3b_shrink_diagnostics.R`; `e3b_shrink_diagnostics.csv`; `e3b_select.csv` |
| Table 5, S13: real-data slopes and calibrated relative efficiency (`cars`, `faithful`) | `experiments/revision_2026-09/e4_real_data.R`; `e4_real_data_calibrated.csv`; `e4_real_data_summary.csv` |
| Table 6, S14: FORGE well 58-32-calibrated error law and prewhitening windows (data: doi:10.15121/1495411, via `FORGE_CSV`) | `experiments/revision_2026-09/e5_forge_calibrated.R`; `e5_forge_calibrated_law.csv`; `e5_forge_calibrated_mc.csv`; `e5_forge_calibrated_windows.csv` |

## Figures

| manuscript figure | supplement artifact |
|---|---|
| Figure 1: PMM2-SLS equivalence | `figures/make_figures.R` (reads `experiments/h1_table_results.csv`); `figures/fig1_h1_equivalence.pdf` |
| Figure S1: symmetric reserve | `figures/make_figures.R` (reads `experiments/pilot_pmm_sls_results.csv`); `figures/fig2_h2_reserve.pdf` |
| Figure S2: Gaussian control | `figures/make_figures.R` (reads `experiments/pilot_pmm_sls_results.csv`); `figures/fig3_gaussian_control.pdf` |
