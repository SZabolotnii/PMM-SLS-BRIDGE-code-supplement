# PMM-SLS Bridge Code Supplement

Supplement for the article:

**Second-Order Least Squares as a Special Case of the Polynomial Maximization Method: A Unification and a Higher-Degree Efficiency Reserve**

This package contains the formal proofs, Monte Carlo scripts, committed result snapshots, and figure-generation code used by the manuscript.

## Layout

- `lean/`: Lean 4 formalization. `lean/PmmSls.lean` is the standalone proof file; `lean/pmmsls/` is the buildable Lake project.
- `experiments/`: R Monte Carlo scripts and the CSV snapshots they regenerate.
- `figures/`: figure-generation script and generated PDF figures used by the manuscript.
- `results/`: stable CSV result snapshots, duplicated from the experiment outputs for inspection.
- `REPRODUCE.md`: exact reproduction commands.
- `MANIFEST.md`: mapping from manuscript claims, tables, and figures to artifacts.

## Requirements

- Lean 4 / Lake matching `lean/pmmsls/lean-toolchain`
- R 4.x
- R packages used by the scripts, including `MASS`
- A TeX installation is not required for the supplement itself

## Reproduction Order

1. Build the Lean project.
2. Re-run the R simulations only if fresh Monte Carlo snapshots are needed.
3. Regenerate the PDF figures.
4. Compare regenerated CSV/PDF artifacts with the committed snapshots.

See `REPRODUCE.md` for commands.
