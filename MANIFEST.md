# Artifact Manifest

This manifest maps the manuscript evidence to the supplement files.

## Formal Claims

| manuscript claim | supplement artifact |
|---|---|
| PMM degree-two coefficient has equivalent standardized and central-moment forms | `lean/PmmSls.lean`; buildable copy in `lean/pmmsls/` |
| Bound `g2 <= 1` and boundary `g2 = 1` iff the third central moment vanishes | `lean/PmmSls.lean`; `lean/pmmsls/` |
| Design-invariant slope efficiency cancellations for Corollary 1 | `lean/PmmSls.lean`; `lean/pmmsls/` |
| General degree-three numerator/denominator and symmetric reduction | `lean/PmmSls.lean`; `lean/pmmsls/` |

## Monte Carlo Claims

| manuscript item | supplement artifact |
|---|---|
| Asymmetric oracle degree-three reserve and degree-two tracking | `experiments/asym_s3_mc.R`; `experiments/asym_s3_mc_results.csv`; `results/asym_s3_mc_results.csv` |
| Heteroskedastic efficiency/consistency boundary | `experiments/hetero_mc.R`; `experiments/hetero_mc.csv`; `results/hetero_mc.csv` |
| Feasible versus oracle degree-three cost and sixth-cumulant instability | `experiments/feasible_vs_oracle_s3.R`; `experiments/feasible_s3.csv`; `results/feasible_s3.csv` |

## Revision Monte Carlo Claims (main-text Tables 2-7, Supplement Tables S7-S13)

All scripts below share `experiments/revision_2026-09/common.R` (`run_cell`, paired-bootstrap `re_boot_se`, B=500, seed=1). `experiments/revision_2026-09/make_tables.py` renders every LaTeX table body listed here directly from the committed CSVs.

| manuscript item | supplement artifact |
|---|---|
| Table 2-3, S7: PMM2/SLS/GMM2/PMM3/GMM3 relative efficiency vs. GMM3 competitor, asymmetric and symmetric error laws | `experiments/revision_2026-09/e1_gmm3_competitor.R`; `e1_gmm3_competitor.csv` |
| Table 4, S8-S9: feasible plug-in PMM2/PMM3 sweep across n and error laws, sixth-cumulant sensitivity | `experiments/revision_2026-09/e2_feasible_sweep.R`; `e2_feasible_sweep.csv` |
| Table 5, S10: body regularization (scalar ridge, m6-ridge, kappa6-shrinkage) and the S in {2,3} pretest-selection rule | `experiments/revision_2026-09/e3_m6_shrinkage_selection.R`; `e3_m6_shrinkage_selection.csv` |
| Table 6, S12: real-data slopes and calibrated-bootstrap relative efficiency (`cars`, `faithful`) | `experiments/revision_2026-09/e4_real_data.R`; `e4_real_data_calibrated.csv`; `e4_real_data_summary.csv` |
| Table 7, S13: FORGE well 58-32-calibrated error law (pooled and Tukey-fenced), relative efficiency and prewhitening windows | `experiments/revision_2026-09/e5_forge_calibrated.R`; `e5_forge_calibrated_law.csv`; `e5_forge_calibrated_mc.csv`; `e5_forge_calibrated_windows.csv` |

## Figures

| manuscript figure | supplement artifact |
|---|---|
| Figure 1: H1 equivalence | `figures/make_figures.R`; `figures/fig1_h1_equivalence.pdf` |
| Figure 2: H2 reserve | `figures/make_figures.R`; `figures/fig2_h2_reserve.pdf` |
| Figure 3: Gaussian control | `figures/make_figures.R`; `figures/fig3_gaussian_control.pdf` |

## Notes

The manuscript intentionally cites the supplement as a single reproduction package. Script names and theorem identifiers are kept here so the article body remains readable and journal-facing.
