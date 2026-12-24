# Reference band for the hopper plot: simulation studies

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

`hopper_plot()` shows the largest absolute Bentler residual correlations of a
fitted model, ordered by size. These studies ask how such a curve can be
compared with what a correct model would produce: does a reference band hold
its nominal level when the model is true, and how much power does it have
against a small misspecification?

The studies led to the design chosen for the package: draws from
the asymptotic distribution of the residuals with the fourth-order moments
taken from the data ("robust" reference), shown as a one-sided band.

## Reference methods compared

| Method | How the reference is obtained | Script |
|---|---|---|
| parametric | normal data simulated from the fitted model, model refitted | `method_parametric.R` |
| bootstrap | centred nonparametric bootstrap (rows resampled, model refitted, residuals centred at the observed ones) | `method_bootstrap.R` |
| asymptotic (robust) | draws from N(0, V), V = Q Γ Q′ / N with Γ from the data | `method_asymptotic.R`, `extended_common.R` |
| asymptotic (normal theory) | the same with the normal-theory Γ at the fitted model | `method_asymptotic.R`, `extended_common.R` |
| elliptical (exploratory) | normal-theory V multiplied by Mardia's relative kurtosis | `extended_common.R` |

Q = I − Δ(Δ′WΔ)⁻¹Δ′W is the residual projector of Maydeu-Olivares & Shi (2017,
*Methodology*, 13, Eq. 6 and 8). V is built from exported lavaan functions
(`lavTech()`) and reproduces the standard errors of `lavaan::lavResiduals()` to
machine precision (see `check_asymptotic.R`, `check_extended.log`).

## The three studies

All use a three-factor CFA, 5 % nominal level and the 15 largest residuals
(the default `n_max`). Misspecified cells omit one residual covariance of 0.10
(N = 500).

| Study | Design | Scripts | Results |
|---|---|---|---|
| First | 9 indicators; normal, heavy-tailed and ordinal (4 categories) data; N = 200, 500, 1000; 500 replicates (300 ordinal); 79 reference draws | `common.R`, `method_*.R`, `run_study.R`, `run_asymptotic_nt.R`, `summarise.R`, `check_*.R` | `results/` |
| Missing data | 9 continuous indicators, MCAR and MAR, FIML with MLR; 500 replicates | `missing_study.R` | `results_missing/` |
| Extended | 9 and 30 indicators; normal, heavy-tailed, two kinds of skewed data and ordinal data; 1000 replicates (500 ordinal); 5000 reference draws; one- and two-sided global rank envelopes | `extended_common.R`, `extended_run.R`, `extended_summarise.R`, `check_extended.R`, `verify_extended.R` | `results_extended/` |

The two skewed generators differ in one respect. `skewed` mixes independent
skewed sources and satisfies the conditions of asymptotic robustness, so normal
theory is asymptotically correct for it. `skewdep` multiplies the rows by a
random scale, which breaks those conditions.

## Main results

Rejection rate of a **true** model (nominal 0.05). First number: test of the
largest residual; second: one-sided simultaneous test over the 15 largest (a
studentized maximum in the first study, the global rank envelope in the
extended study).

First study, 9 indicators (ranges over N):

| Data | parametric | bootstrap | asymptotic robust | asymptotic normal theory |
|---|---|---|---|---|
| normal | .036–.048 / .034–.056 | .034–.050 / .030–.058 | .032–.054 / .038–.062 | .036–.050 / .048–.070 |
| heavy tails | .656–.692 / .828–.876 | .026–.054 / .016–.042 | .030–.052 / .018–.036 | .672–.696 / .844–.888 |
| ordinal | .040–.053 / .040–.067 | .033–.057 / .030–.053 | .040–.077 / .023–.067 | not applicable |

Extended study, robust reference (ranges over N):

| Data | 9 indicators | 30 indicators |
|---|---|---|
| normal | .040–.050 / .042–.052 | .042–.055 / .029–.050 |
| ordinal | .038–.054 / .032–.060 | .042–.048 / .024–.050 |
| skewed | .033–.047 / .032–.041 | .018–.027 / .004–.027 |
| heavy tails | .023–.041 / .018–.034 | .003–.022 / .002–.011 |
| skewdep | .011–.041 / .016–.036 | .001–.020 / .000–.008 |

What follows from them:

- The robust reference never exceeds the nominal level beyond Monte Carlo
  error, with complete and with missing data (missing-data study: .010–.054 for
  the largest residual).
- It is as accurate as the centred bootstrap and needs no refitting.
- With non-normal continuous data it is conservative, and more so in larger
  models: with 30 indicators the upper limit is 6–27 % too high. The reference
  median is accurate (0.95–1.04 of the true median).
- References that assume normality (parametric, normal theory) reject a true
  model in 22–100 % of replicates when the data have heavy tails or a random
  row scale.
- The elliptical correction fails in both directions (band 16–19 % too wide
  for 9 skewed indicators; rejection rates of 10–88 % with 30 heavy-tailed
  indicators).
- The one-sided band has more power than the two-sided one (0.34 against 0.27
  for 9 normal indicators) and holds its level.
- Power against one omitted residual covariance of 0.10 at N = 500 matches an
  ideal test for normal data (0.34 with 9 and 0.14 with 30 indicators) and is
  lower for non-normal data (0.01–0.10 with 30 indicators). Even the ideal test
  reaches only 0.05–0.18 with 30 indicators.
- The envelope index of Eq. 15 of Myllymäki et al. (2017), computed from the
  simulated curves only, is liberal by one rank for a new curve; the
  conservative index lowers rejection rates by at most 0.006 (one-sided) and
  0.010 (two-sided).

Full tables: `results/summary.csv`, `results/band.csv`,
`results_missing/summary.csv`, `results_extended/summary.csv` (column
definitions at the top of `extended_summarise.R`), `results_extended/pooled.csv`
and the printed version `results_extended/summary_printout.txt`.

## Which information matrix for the normal-theory reference?

lavaan uses the observed information matrix for `estimator = "MLR"` and
`missing = "ml"`. `information_study.R` compares four definitions of the reference
for such fits. W is the matrix in Q, and both information matrices are those of the
saturated model at the fitted model:

| Definition | W | Γ | In the package |
|---|---|---|---|
| observed | observed | inverse of observed | no |
| hybrid | observed | inverse of expected | no |
| expected | expected | inverse of expected | `reference = "normal"` |
| robust | observed | from the data | `reference = "robust", information = "observed"` |

When this study was made, the last definition was the only robust reference for these
fits. The default of the package is now `information = "expected"`; it was compared with the
observed information in `../resid-qq-envelope/` (`dev/decisions.md`, entry 26).

Design: three factors with nine indicators (df = 24), normal data, N = 300, 2000
replicates per cell, one-sided envelope test of the 15 largest residuals with the
package code (extreme rank length, 2000 draws), nominal level 0.05. MCAR: 20 %
missing in y4-y9; MAR: y4-y9 missing with probability plogis(-1.4 + 1.5 y1). The
misspecified model omits a residual covariance of 0.20 and a cross-loading of 0.30.
Rejection rates (Monte Carlo standard error of a rate of 0.05: 0.005):

| Model | Data | observed | hybrid | expected | robust |
|---|---|---|---|---|---|
| true | complete, MLR | .026 | .038 | .046 | .036 |
| true | FIML, MCAR | .024 | .043 | .057 | .038 |
| true | FIML, MAR | .023 | .072 | .093 | .035 |
| misspecified | complete, MLR | .891 | .942 | .952 | .928 |
| misspecified | FIML, MCAR | .609 | .769 | .802 | .734 |
| misspecified | FIML, MAR | .540 | .784 | .820 | .691 |

- With the observed information the test rejects a true model in only half of the
  nominal rate and has the lowest power. In addition its V is indefinite for some
  models that fit poorly.
- The expected information holds the level with complete data and MCAR. With MAR
  data it rejects a true model too often: it is consistent only for MCAR or
  complete data (Savalei & Rosseel, 2022, p. 168).
- The robust reference stays below the nominal level in all three cases, which is
  why the documentation recommends it for missing data.

Seven replicates with a negative variance estimate were left out in each of the two
FIML cells with the misspecified model.

Limits: one model, one sample size, normal data only, one MAR mechanism. Full
table: `results_information/summary.csv` (columns explained at `info_summary()`).

## How many draws?

`draws_study.R` measures the Monte Carlo error of the limits. It calls `resid_reference()`
with its defaults (robust reference, 15 residuals) 200 times with different seeds for each
number of draws. Models: the example of its help page (9 indicators, N = 301) and replicate
1 of the cell `p30_normal_null_N500` of the extended study (30 normal indicators, N = 500),
both with `estimator = "ML"`. The table gives the standard deviation of the limits over the
seeds in percent of their mean, averaged over the 15 ranks (for the simultaneous limits
also the range), and the seconds of one call:

| Indicators | Draws | Simultaneous limits | Pointwise limits | Seconds |
|---|---|---|---|---|
| 9 | 2000 | 1.8 (1.5-2.1) | 1.0 | 0.16 |
| 9 | 5000 | 1.1 (0.9-1.3) | 0.6 | 0.17 |
| 9 | 10000 | 0.8 (0.7-0.9) | 0.4 | 0.20 |
| 9 | 20000 | 0.5 (0.4-0.6) | 0.3 | 0.29 |
| 30 | 2000 | 0.8 (0.7-1.4) | 0.5 | 1.69 |
| 30 | 5000 | 0.5 (0.5-0.8) | 0.3 | 2.06 |
| 30 | 10000 | 0.4 (0.3-0.6) | 0.2 | 2.51 |
| 30 | 20000 | 0.3 (0.2-0.4) | 0.2 | 3.41 |

`resid_cor()` alone, which computes the residuals and lavaan's standard errors, takes 0.05
and 0.66 seconds. The default of the package is 10000 draws, also for `resid_qq()`, whose
limits and p-values vary more (`dev/decisions.md`, entry 31). The studies on this page used
other numbers. Full tables: `results_draws/summary.csv` and `results_draws/limits.csv`
(columns explained in the header of the script).

## Limitations

- Only `n_max = 15`, N of at least 200, three-factor models and a single
  omitted residual covariance of one size.
- The extended study covers complete data, single-group models and the delta
  parameterization only; missing data were studied with 9 indicators.
- The cause of the conservativeness with non-normal data was not isolated and
  no correction was tried.
- The envelope code of the studies (`extended_common.R`) was checked against a
  naive implementation, not against the GET package. The package's own
  `.global_envelope()` is compared with GET in `check_envelope_get.R`.

## Running the studies

From the repository root; `<workers>` is the number of worker processes and
must not exceed the cores available on the machine.

```sh
# first study: one call per method, then the normal-theory variant
Rscript dev/simulations/hopper-reference/run_study.R parametric <workers>
Rscript dev/simulations/hopper-reference/run_study.R bootstrap <workers>
Rscript dev/simulations/hopper-reference/run_study.R asymptotic <workers>
Rscript dev/simulations/hopper-reference/run_asymptotic_nt.R
Rscript dev/simulations/hopper-reference/summarise.R

# missing data
Rscript dev/simulations/hopper-reference/missing_study.R check
Rscript dev/simulations/hopper-reference/missing_study.R run <workers>
Rscript dev/simulations/hopper-reference/missing_study.R summary

# extended study (blocks A, B, C or "all"; an interrupted run can be restarted)
Rscript dev/simulations/hopper-reference/check_extended.R
Rscript dev/simulations/hopper-reference/extended_run.R run all <workers>
Rscript dev/simulations/hopper-reference/extended_run.R report all
Rscript dev/simulations/hopper-reference/extended_summarise.R
Rscript dev/simulations/hopper-reference/verify_extended.R

# information matrix of the normal-theory reference (needs the installed lavDiag)
Rscript dev/simulations/hopper-reference/information_study.R run <workers>
Rscript dev/simulations/hopper-reference/information_study.R summary

# Monte Carlo error and time for different numbers of draws (needs the installed lavDiag)
Rscript dev/simulations/hopper-reference/draws_study.R <workers>

# envelope code of the package against the GET package (needs GET, not a dependency)
Rscript dev/simulations/hopper-reference/check_envelope_get.R
```

`check_envelope_get.R` is independent of the studies: it compares
`.global_envelope()` in `R/resid_reference_helpers.R` with GET on random curves and
explains in its header why the limits can differ by one curve.

The run scripts accept a replicate limit for a smoke run (see their headers);
smoke runs write to `results*_smoke/`.

Seeds are fixed per cell and replicate, so every method analyses the same
datasets and a rerun reproduces the stored results.

## What is tracked in git

Scripts, summary tables, run logs and the prototype figure. The per-cell result
files (`*.rds`, about 110 MB) and the smoke runs are ignored by `.gitignore`
and exist only on the machine that ran the study; rerun the scripts to recreate
them.

`prototype_reference.R` is the first sketch of the band (it draws
`prototype_reference.png`). The package code is to be based on `extended_common.R`,
not on the prototype.

## Notes on the stored runs

- Run on Windows 11 with R 4.6.2 and lavaan 0.7.4, on 21 and 22 December 2026;
  `draws_study.R` on 23 December 2026 (23:03 to 23:11, 10 workers; only short scripts ran
  at the same time).
- Extended study: block A was restarted once after a fix of the task dispatch
  in `extended_run.R` (results unaffected). `results_extended/progress.log`
  therefore has two `START A` lines, and the run times of
  `p09_normal_null_N500` and `p09_normal_null_N1000` are inflated.
- Because `extended_run.R` was edited while blocks B and C were running, their
  main processes ended with a parse error after all their cells and the
  `BLOCK DONE` line had been written. The stored script was afterwards run on
  a smoke cell and reproduced the earlier smoke result exactly.
- In 84 replicates (30 indicators, non-normal data) the one-sided 95 %
  simultaneous limit lies below the two-sided pointwise 97.5 % limit. This is
  legitimate: the envelope index is above 125 of 5000 in all of them (see
  `results_extended/verify_extended.txt`).
- The absolute path of the results directory in the first and last line of
  `results_extended/summary_printout.txt` was replaced by the relative path.

## References

- Maydeu-Olivares, A., & Shi, D. (2017). Effect sizes of model misfit in
  structural equation models: Standardized residual covariances and residual
  correlations. *Methodology*, 13(Supplement), 23–30.
- Myllymäki, M., Mrkvička, T., Grabarnik, P., Seijo, H., & Hahn, U. (2017).
  Global envelope tests for spatial processes. *Journal of the Royal
  Statistical Society: Series B*, 79, 381–404.
- Myllymäki, M., & Mrkvička, T. (2024). GET: Global envelopes in R. *Journal of
  Statistical Software*, 111(3).
- Savalei, V., & Rosseel, Y. (2022). Computational options for standard errors and
  test statistics with incomplete normal and nonnormal data in SEM. *Structural
  Equation Modeling*, 29(2), 163–181.
- Browne, M. W. (1984). Asymptotically distribution-free methods for the
  analysis of covariance structures. *British Journal of Mathematical and
  Statistical Psychology*, 37, 62–83.
