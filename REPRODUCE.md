# Reproduction Commands

Run commands from the root of this supplement unless noted otherwise.

## 1. Lean 4 Formal Verification

```sh
cd lean/pmmsls
lake exe cache get
lake build
```

The build checks the Lean development with no additional axioms and no incomplete proofs.

## 2. R Monte Carlo Scripts

The CSV files committed in `experiments/` and `results/` are the stable snapshots cited by the article. Re-running scripts overwrites the corresponding files in `experiments/`.

```sh
Rscript experiments/asym_s3_mc.R
Rscript experiments/hetero_mc.R
Rscript experiments/feasible_vs_oracle_s3.R
```

These are the scripts needed for the main PMM-SLS bridge claims. They are seeded, but exact byte identity can vary across R and BLAS versions.

## 2b. Revision Monte Carlo Scripts (main-text Tables 2-7, Supplement S7-S13)

```sh
cd experiments/revision_2026-09
Rscript e1_gmm3_competitor.R
Rscript e2_feasible_sweep.R
Rscript e3_m6_shrinkage_selection.R
Rscript e4_real_data.R
Rscript e5_forge_calibrated.R
python3 make_tables.py
```

`make_tables.py` reads the CSVs in this directory and writes one file per table body into `tables_tex/` (not committed), matching the tables pasted into the manuscript and supplement. `common.R` seeds every bootstrap SE with `seed = 1`; RE values are deterministic, bootstrap SEs may drift in the last digit across R/BLAS versions.

## 3. Figure Regeneration

```sh
Rscript figures/make_figures.R
```

Expected outputs:

- `figures/fig1_h1_equivalence.pdf`
- `figures/fig2_h2_reserve.pdf`
- `figures/fig3_gaussian_control.pdf`

## 4. Snapshot Checks

After re-running simulations, compare regenerated outputs against the committed snapshots:

```sh
diff -u results/asym_s3_mc_results.csv experiments/asym_s3_mc_results.csv
diff -u results/hetero_mc.csv experiments/hetero_mc.csv
diff -u results/feasible_s3.csv experiments/feasible_s3.csv
```

Treat small Monte Carlo drift as an environment difference unless the manuscript-level values change materially.
