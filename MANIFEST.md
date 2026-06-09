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
## Figures

| manuscript figure | supplement artifact |
|---|---|
| Figure 1: H1 equivalence | `figures/make_figures.R`; `figures/fig1_h1_equivalence.pdf` |
| Figure 2: H2 reserve | `figures/make_figures.R`; `figures/fig2_h2_reserve.pdf` |
| Figure 3: Gaussian control | `figures/make_figures.R`; `figures/fig3_gaussian_control.pdf` |

## Notes

The manuscript intentionally cites the supplement as a single reproduction package. Script names and theorem identifiers are kept here so the article body remains readable and journal-facing.
