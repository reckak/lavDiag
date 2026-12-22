# Simulation studies

Index of the simulation studies in this directory: the question each one
answers, its design, its main result and its files. Developer material, not
part of the built package (`dev/` is in `.Rbuildignore`). The decisions that
rest on these studies are in `dev/decisions.md`; the numbers in the last column
of the index are its entries.

## Index

| Study | Question | Files | Decisions |
|---|---|---|---|
| Share of re-scored cases | From which share of re-scored factor scores do the item curves of `item_data()` show misfit that is not in the data? | `extreme_share.R`, `extreme_share.csv` | 12 |
| Misfit on plausible values | How large does the real misfit of an item look on plausible values? | `pv_misfit.R` | 11 |
| Reference band for the hopper plot | How large are the largest residual correlations of a correct model, and does a reference band hold its level? | `hopper-reference/` (with its own `README.md`) | 13-19 |

## Share of re-scored cases

- **Question:** cases without a finite ML factor score are re-scored with EBM
  by `factor_scores()`. From which share of such cases do the empirical item
  curves of `item_data(scores = "ml")` show misfit although the model is
  correct?
- **Design:** correct one-factor models for ordinal items, N = 1000, WLSMV; 3,
  4, 6, 9 or 12 items, 2, 3 or 5 equally likely categories, standardized
  loadings 0.5 or 0.8; 20 replications per cell, 600 data sets. Each data set
  goes through `item_data()` with the default scores, with the true latent
  values in place of the scores, and with plausible values (two draws).
  Measures, averaged over the items: the RMSE between the model-implied and the
  empirical curve as a share of the item's range (`rmse_*`), and the share of
  cases at which the model-implied curve lies outside the 95% band of the
  empirical curve (`out_*`).
- **Main result** (RMSE in percent of the item's range, by share of re-scored
  cases):

  | Share re-scored | Data sets | True values | ML scores | Plausible values |
  |---|---|---|---|---|
  | 2.5-5% | 85 | 1.30 | 1.06 | 0.87 |
  | 5-10% | 91 | 1.34 | 1.89 | 0.91 |
  | 10-20% | 125 | 1.43 | 6.61 | 0.86 |
  | 20-40% | 130 | 1.77 | 16.55 | 1.14 |

  Up to 5% re-scored cases the curves on ML scores agree with the model at
  least as well as the curves on the true values; above that they are worse,
  and quickly so. Plausible values stay at or below the reference. The whole
  table, with the second measure and the caveats (scales of three items, large
  N), is in `dev/architecture.md`, "Re-scored cases and item curves".
- **Files:** `extreme_share.R` (the header describes the design) and
  `extreme_share.csv` (one row per data set). The script prints the summary
  tables; they are means of the CSV columns by bins of `share_rescored` and by
  design cell, so they can be recomputed from the CSV.
- **Run:** `Rscript dev/simulations/extreme_share.R` from the repository root;
  with `SIM_WORKERS=6` about 35 minutes, sequentially about 3 hours (script
  header).

## Misfit on plausible values

- **Question:** plausible values are drawn under the fitted model. How large
  does the misfit of an item that does not follow the model look on them,
  compared with the true latent values and with the default factor scores?
- **Design:** one factor, ordinal items with three categories, N = 3000, 6 or
  12 items, 3 replications per scale length, WLSMV. All items but the last are
  linear in the latent variable; the last has a quadratic component, and the
  one-factor model is fitted as if it were linear. `item_data()` runs on the
  default scores, on the true latent values and on 5 plausible values. Measure:
  cases are split into 20 quantile bins of the latent column; RMSE over the
  bins of the mean observed minus the mean model-implied item score, in
  percent of the item's range.
- **Main result:** on plausible values the misfitting item reaches 5.9 (6
  items) and 9.0 (12 items) against 12.8 and 12.9 on the true values, that is
  46% and 70% of its size there. It still stands out against the other items
  (about 2.5): the ratio is 2.3 and 3.6.
- **Files:** `pv_misfit.R` only. The script prints its tables and stores no
  output, so these numbers come from the table in `dev/architecture.md`, "Real
  misfit on plausible values", and cannot be checked against a tracked result
  file. Rerun the script to reproduce them.
- **Run:** `Rscript dev/simulations/pv_misfit.R` from the repository root,
  about 10 minutes (script header).

## Reference band for the hopper plot

`hopper-reference/README.md` describes the designs, the commands, the results,
the limitations and the stored runs. In short:

- **Question:** `hopper_plot()` shows the largest absolute residual
  correlations of a model. How can they be compared with those of a correct
  model: does a reference band hold its nominal level, and how much power does
  it have against a small misspecification?
- **Design:** three-factor CFA models, the 15 largest residuals, nominal level
  0.05; the misspecified models omit one residual covariance of 0.10
  (N = 500).

  | Study | Design | Results |
  |---|---|---|
  | First | 9 indicators; normal, heavy-tailed and ordinal data; N = 200, 500, 1000; 500 replicates (300 ordinal). Compares parametric simulation, a centred bootstrap and asymptotic draws with Gamma from the data ("robust") or from normal theory. | `results/summary.csv`, `results/band.csv` |
  | Missing data | 9 continuous indicators (normal, heavy-tailed), MCAR and MAR, FIML with MLR; 500 replicates. | `results_missing/summary.csv` |
  | Extended | 9 and 30 indicators; normal, heavy-tailed, two kinds of skewed data, ordinal data; 1000 replicates (500 ordinal); 5000 draws; one- and two-sided global rank envelopes; an elliptical correction. | `results_extended/summary.csv`, `results_extended/pooled.csv` |
  | Information matrix | 9 normal indicators, N = 300, 2000 replicates; complete data with MLR, FIML under MCAR and MAR; four definitions of the normal-theory reference. | `results_information/summary.csv` |

- **Main results** (rejection rates of a correct model unless stated):
  - The robust reference never exceeds the nominal level beyond Monte Carlo
    error, with complete and with missing data, and is as accurate as the
    bootstrap without refitting the model.
  - With non-normal continuous data it is conservative, more so in larger
    models: with 30 indicators its upper limit for the largest residual is
    6-27% too high.
  - References that assume normality reject 66-70% of the correct models with
    heavy tails (first study, test of the largest residual).
  - The one-sided envelope has more power than the two-sided one (.339 against
    .270 for 9 normal indicators). Power is low in large models: .140 with 30
    normal indicators, where a test with the exact null distribution reaches
    .05-.18 over the data types.
  - For the normal-theory reference of MLR and FIML fits, the expected
    information holds the level with complete data and under MCAR (.046,
    .057) but not under MAR (.093); the observed information gives .023-.026
    and the robust reference .035-.038.
- **Other files:** `check_envelope_get.R` compares the envelope code of the
  package with the GET package (GET is not a dependency); the `check_*.R` and
  `verify_extended.R` scripts verify the code of the studies.

## Adding a study

- Give the study its own directory here with a `README.md`: the question, the
  design, how to run it, the main results with the file each number comes
  from, the limitations, what is tracked, and notes on the stored run (machine,
  versions of R and lavaan, dates, anything irregular). The two oldest studies
  are single scripts in this directory with a header comment instead; they
  predate this rule.
- Add a row to the index above, and record the decisions that follow from the
  study in `dev/decisions.md`, in the same pull request.
- Fix the seeds per cell and replicate, so that a rerun reproduces the stored
  results and all methods analyse the same data sets.
- Track scripts, summary tables (CSV), run logs and the README. Per-cell
  result files (`*.rds`) and smoke runs (`results*_smoke/`) are ignored by
  `.gitignore` (decision 24). No absolute paths in tracked files; the scripts
  run from the repository root.
- The number of worker processes must not exceed the cores available on the
  machine. Workers load the installed lavDiag, not the code of the working
  tree (`dev/development.md`, "Parallel code and `load_all()`"): install the
  version under study before the run, and do not reinstall the package while a
  study is running.
