# PMM-SLS Bridge Code Supplement

Supplement for the article:

**Second-Order Least Squares as a Special Case of the Polynomial Maximization Method**

This package contains the formal proofs, Monte Carlo scripts, committed result snapshots, and figure-generation code used by the manuscript.

## Layout

- `lean/`: Lean 4 formalization. `lean/PmmSls.lean` is the standalone proof file; `lean/pmmsls/` is the buildable Lake project.
- `experiments/`: R Monte Carlo scripts and the CSV snapshots they regenerate. `experiments/asym_s3_mc.R`, `feasible_vs_oracle_s3.R`, `hetero_mc.R` are the pilot scripts behind the supplementary pilot tables (Supplement S2-S6), and `h1_table.R` (Table S2, M = 4000) and `pilot_pmm_sls.R` (Tables S5-S6, M = 500) generate the remaining pilot tables and the data behind the figures; `experiments/revision_2026-09/` is the full revision suite behind the main-text Tables 2-7 and Supplement Tables S7-S13 (GMM3 competitor, feasible-sample sweep, m6-shrinkage/selection, real-data calibration, FORGE-calibrated error law), including the `make_tables.py` script that renders every table body from the committed CSVs, and `verify_tables.py`, which re-runs that rendering and checks that all 199 table rows in the manuscript and its supplement are typeset with exactly the cells the CSVs produce (against the fixtures in `expected_tables/` when the manuscript sources are absent). `experiments/revision_2026-11/` holds the round-2 additions: exact population constants (`analytic_constants.py`) and the kappa6-shrinkage diagnostics (`e3b_shrink_diagnostics.R`).
- `figures/`: figure-generation script and generated PDF figures used by the manuscript.
- `results/`: stable CSV result snapshots, duplicated from the pilot experiment outputs for inspection.
- `REPRODUCE.md`: exact reproduction commands.
- `MANIFEST.md`: mapping from manuscript claims, tables, and figures to artifacts.

## Requirements

- Lean 4 / Lake matching `lean/pmmsls/lean-toolchain`
- R 4.x
- R packages used by the scripts, including `MASS`
- Python 3 (standard library only) for `experiments/revision_2026-09/make_tables.py` and `verify_tables.py`
- A TeX installation is not required for the supplement itself

## Reproduction Order

1. Build the Lean project.
2. Re-run the R simulations only if fresh Monte Carlo snapshots are needed.
3. Regenerate the PDF figures.
4. Compare regenerated CSV/PDF artifacts with the committed snapshots.

See `REPRODUCE.md` for commands.

## Changes

### Round-2 revision (AISM-D-26-00101R1, 2026-11)

- `hetero_mc.R`: the comparator formerly called `sls_cond` is feasible weighted least squares and is now named `wls_feasible` / `WLS_feasible` (numbers unchanged).
- `experiments/revision_2026-11/analytic_constants.py`: exact gamma_4, gamma_6, 1/g_2, 1/g_3 for all reference laws; `make_tables.py` prints these instead of sample estimates.
- `feasible_vs_oracle_s3.R`: `oracle_invg` now returns 1/g_S (it returned g_S); only the `inv_g*` columns changed.
- `experiments/revision_2026-11/e3b_shrink_diagnostics.R`: replay of the kappa6-shrinkage variant with a positive-definiteness guard, real convergence checks and the per-replication degree-selection record (`e3b_select.csv`).
- `h1_table.R` and `pilot_pmm_sls.R`: generators for Tables S2, S5 and S6; `figures/make_figures.R` reads their CSVs instead of typed summaries.
- `e5_forge_calibrated.R`: the data path is set with the `FORGE_CSV` environment variable (public source doi:10.15121/1495411).
- `verify_tables.py`: expected-table fixtures for use without the manuscript sources; reports its coverage (199 rows, E4 included).
- Figures are written with embedded fonts.
- `REPRODUCE.md`: all commands run from the repository root with explicit replication counts.
