# PMM-SLS Bridge Code Supplement

Supplement for the article:

**Second-Order Least Squares as a Special Case of the Polynomial Maximization Method**

This package contains the formal proofs, Monte Carlo scripts, committed result snapshots, and figure-generation code used by the manuscript.

## Layout

- `lean/`: Lean 4 formalization. `lean/PmmSls.lean` is the standalone proof file; `lean/pmmsls/` is the buildable Lake project.
- `experiments/`: R Monte Carlo scripts and the CSV snapshots they regenerate. `experiments/asym_s3_mc.R`, `feasible_vs_oracle_s3.R`, `hetero_mc.R` are the pilot scripts behind the supplementary pilot tables (Supplement S2-S6); `experiments/revision_2026-09/` is the full revision suite behind the main-text Tables 2-7 and Supplement Tables S7-S13 (GMM3 competitor, feasible-sample sweep, m6-shrinkage/selection, real-data calibration, FORGE-calibrated error law), including the `make_tables.py` script that renders every table body from the committed CSVs, and `verify_tables.py`, which re-runs that rendering and checks that all 189 table rows in the manuscript and its supplement are typeset with exactly the cells the CSVs produce.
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
