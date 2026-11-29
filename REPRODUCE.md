# Reproduction Commands

Run every command from the root of this repository. Each script writes its committed CSV
snapshot by default (or the path in `OUT`) and creates the directory it writes to. The
replication counts below are the ones the manuscript reports; several scripts default to a
smaller count, so pass the count explicitly.

Environment used for the manuscript: R 4.5.3, EstemPMM 0.5.0, gmm, lmtest; Python 3 with
sympy (for the exact constants). Seeds are fixed. Exact byte identity can vary across R and
BLAS versions; bootstrap standard errors may drift in the last digit.

## 1. Lean 4 formal verification

```sh
cd lean/pmmsls
lake exe cache get
lake build
```

The build checks the Lean development with no additional axioms and no incomplete proofs.

## 2. Pilot tables of the original submission (Supplement Tables S2-S6, Figures)

```sh
Rscript experiments/h1_table.R                                   # Table S2, M = 4000
Rscript experiments/pilot_pmm_sls.R 500 50,100,200,500,1000      # Tables S5-S6, M = 500
Rscript experiments/asym_s3_mc.R                                 # Tables S3-S4, M = 10000
Rscript figures/make_figures.R                                   # Figure 1 and Figures S1-S2
```

`h1_table.R` and `pilot_pmm_sls.R` reproduce Tables S2, S5 and S6 to the printed digits.
`figures/make_figures.R` draws the figures from `experiments/h1_table_results.csv` and
`experiments/pilot_pmm_sls_results.csv`.

## 3. Scope and feasibility scripts

```sh
Rscript experiments/hetero_mc.R                                  # Supplement Table S12
Rscript experiments/feasible_vs_oracle_s3.R                      # feasible vs oracle pilot
```

`hetero_mc.R` compares unconditional PMM2 with OLS and with feasible and oracle weighted
least squares (`WLS_feasible`, `WLS_oracle`); neither WLS is optimal conditional SLS.

## 4. Revision experiments (main-text Tables 2-6, Supplement Tables S7-S11, S13-S14)

```sh
Rscript experiments/revision_2026-09/e1_gmm3_competitor.R 2000
Rscript experiments/revision_2026-09/e2_feasible_sweep.R 2000
Rscript experiments/revision_2026-09/e3_m6_shrinkage_selection.R 1000
Rscript experiments/revision_2026-11/e3b_shrink_diagnostics.R 1000
Rscript experiments/revision_2026-09/e4_real_data.R 2000 2000
FORGE_CSV=/path/to/Well_58-32_processed_pason_log.csv \
  Rscript experiments/revision_2026-09/e5_forge_calibrated.R 2000
python3 experiments/revision_2026-11/analytic_constants.py
python3 experiments/revision_2026-09/make_tables.py
python3 experiments/revision_2026-09/verify_tables.py
```

- E1 and E2 default to `M = 1000`; the manuscript uses `M = 2000`, passed above.
- `e3b_shrink_diagnostics.R` replays E3 on its seeds. It adds the positive-definiteness and
  convergence diagnostics of the kappa6-shrinkage, the guarded variant, and the pretest
  frequencies and paired MSE differences on the same replications (Supplement Tables S10-S11).
- The FORGE log is not redistributed. Download `Well_58-32_processed_pason_log.csv` from the
  Geothermal Data Repository, "Utah FORGE: Drilling Data for Student Competition",
  https://doi.org/10.15121/1495411 (CC BY 4.0), and point `FORGE_CSV` at it.
- `analytic_constants.py` computes the exact population cumulants and asymptotic constants
  printed in Tables 4, S8 and S9 from the closed-form moments of each law.
- `make_tables.py` writes every generated table body into `tables_tex/` (not committed).
- `verify_tables.py` re-derives all 199 generated table rows from the CSVs. It checks each row
  against the bodies frozen from the typeset manuscript in `expected_tables/`; pass the
  directory of the LaTeX sources to check against them instead. It prints the rows checked
  per table. Not covered: the Lean map (Table S1) and the pilot tables S2-S6, which section 2
  regenerates.

## 5. Snapshot checks

```sh
diff -u results/asym_s3_mc_results.csv experiments/asym_s3_mc_results.csv
diff -u results/hetero_mc.csv experiments/hetero_mc.csv
diff -u results/feasible_s3.csv experiments/feasible_s3.csv
```

Treat small Monte Carlo drift as an environment difference unless the manuscript-level values
change materially.
