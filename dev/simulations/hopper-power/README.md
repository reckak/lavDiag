# Largest residual or envelope: power of the tests behind `hopper_plot()`

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: proposed (2026-12-30).** The code is checked, and trial runs on Windows and on GitHub
passed. The full run waits for the maintainer. Only the asymptotic map below has results.

## Question

`resid_reference(plot = "hopper")` returns one p-value, that of a global envelope over the 15 largest
absolute residual correlations. In the ten misspecified cells of `../hopper-reference/` the test of the
largest residual alone had more power, but each of them omitted a single residual covariance.

1. Does the envelope have more power if the misfit is spread over many pairs?
2. How do both compare with Holm's correction in `resid_cor()`, a test of SRMR = 0 and the chi-square
   test, at which actual level?
3. What happens to the level if a user looks at both p-values, and is there one test that is good in
   both situations?

## Tests

All tests of a dataset use the same fit and, except the last three, the same 1999 draws from the robust
reference with the expected information (the defaults of the package). Nominal level .05.

| Test | Definition |
|---|---|
| `max` | the largest residual: `resid_reference(n_max = 1)` |
| `env5`, `env15` | one-sided envelope of the 5 or 15 largest; `env15` is the default of the package |
| `minp` | the smaller p-value of `max` and `env15`, calibrated with the same draws |
| `srmr` | the sum of the squared residual correlations, a simulated test of SRMR = 0 |
| `maxz` | the largest residual divided by its standard error, with the joint distribution |
| `holm` | the smallest `p_adjusted` of `resid_cor()`: at least one filled point in `hopper_plot()` |
| `chisq` | the test that lavaan reports: standard (ML), Yuan-Bentler (MLR), scaled and shifted (WLSMV) |
| `chisq_sb` | Satorra-Bentler, for the MLR fits only |

`summarise.R` adds two rules: `either` (`max` or `env15` rejects at .05, no correction) and `either_2`
(each at .025). `reject_adj` in `power.csv` uses the critical p-value from the correct model with the same
data, so that tests are compared at the same actual level.

## Design

- **Fitted models:** `one10` (one factor, 10 items), `three9` and `three30` (three factors with 3 or 10
  items each). Loadings .8, .7, .6 in turn, factor correlations .4, as in `../hopper-reference/`.
- **Data:** normal with ML; heavy tails (10% of the rows with nine times the variance) with MLR; four
  ordered categories with WLSMV.
- **Correct models:** N = 200, 500 and 1000; 2000 replicates (27 cells).
- **Misspecified models:** N = 500; 1000 replicates (30 cells).

  | Scenario | What the model omits | `one10` | `three9` | `three30` |
  |---|---|---|---|---|
  | `single` | one residual covariance, the reference point | .08 | .10 | .13 |
  | `cross` | cross-loadings of 3 or 6 items | - | .12 | .09 |
  | `factor` | a factor: 3 or 5 items belong to one of their own; correlation with the merged one | .92 | - | .85 |
  | `method` | a method factor of the reverse-worded items (5 of 10, 3 of 9, 15 of 30); loadings | .25 | .27 | .26 |

- **Sizes** were chosen with the map below, so that with normal data `max` or `env15` has a power of about
  .4 to .7. Exception: `factor` in `three30`, where both have none. The loadings on the method factor are
  at or below those that Reise et al. (2016, Table 2, p. 822, ML) report for the reverse-worded items of
  the Rosenberg Self-Esteem Scale (.26 to .41).
- Recoding a reverse-worded item changes the sign of its residual correlations, not their size, so the
  tests do not depend on it. In a one-factor model, a method factor whose loadings are proportional to those
  on the trait is the same as a second, correlated factor.
- **Seeds:** 10000 times the number of the cell plus the replicate for the data, 1000000 more for the draws.

## Asymptotic map

`map.R` needs no datasets: it fits the misspecified model to the population and draws the residuals from
their asymptotic normal distribution. Power at N = 500 for the sizes of the study (`results/map.csv`,
rows with `in_study`; the file has 5 or 6 sizes per scenario and envelopes of 3 to 30 residuals):

| Model | Scenario | `max` | `env15` | `minp` | `srmr` | `maxz` | `holm` | `chisq` |
|---|---|---|---|---|---|---|---|---|
| `one10` | `single` | .53 | .41 | .49 | .33 | .32 | .32 | .21 |
| `one10` | `factor` | .48 | .55 | .57 | .65 | .60 | .59 | .61 |
| `one10` | `method` | .19 | .65 | .58 | .74 | .36 | .35 | .72 |
| `three9` | `single` | .48 | .36 | .44 | .25 | .32 | .30 | .34 |
| `three9` | `cross` | .18 | .60 | .54 | .65 | .46 | .44 | .62 |
| `three9` | `method` | .48 | .42 | .47 | .40 | .29 | .27 | .52 |
| `three30` | `single` | .45 | .37 | .43 | .09 | .33 | .33 | .17 |
| `three30` | `cross` | .37 | .64 | .59 | .78 | .52 | .51 | .35 |
| `three30` | `factor` | .06 | .06 | .06 | .28 | .92 | .92 | .93 |
| `three30` | `method` | .19 | .48 | .41 | .89 | .42 | .40 | 1.00 |

These are predictions for normal data. The level of the tests, non-normal and ordinal data, and finite
samples need the full run.

## Running it

From the repository root, in a POSIX shell. Each task is one R process that loads the working tree.

```sh
export OMP_NUM_THREADS=1
D=dev/simulations/hopper-power
Rscript $D/check.R
Rscript $D/map.R | tr -d '\r' | xargs -P 7 -I{} sh -c "Rscript $D/map.R {} $D/results"
Rscript $D/map.R merge $D/results
Rscript $D/run.R | tr -d '\r' | xargs -P 8 -I{} sh -c "Rscript $D/run.R {} $D/results"
Rscript $D/summarise.R $D/results
```

A stopped run continues with the same command. Expected time on the computer named below: about 6 hours with
eight processes (50 hours of process time, extrapolated from 5 replicates per cell with eight processes on
an AMD Ryzen 5 5600 with 6 cores and 12 threads).

### Running on GitHub Actions

`.github/workflows/item-fit-study.yaml` runs this study with the input `study=hopper-power`. The limits of
GitHub and what to do when a job fails are described in `../item-fit-reference/README.md`, "Running on
GitHub Actions"; only the directory differs. The inputs `reference` and `ml` have no effect.

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=hopper-power -f lavaan=cran \
  -f cells=. -f datasets=2000 -f datasets_misfit=1000 -f chunk=500 -f out=results_actions
```

- This is the full run: 168 jobs with four processes each (`chunk_plan.R` lists them).
- Expected time: about 30 minutes, if GitHub runs 20 jobs at a time (21 hours of process time, extrapolated
  from the trial run 52636580320 with 20 replicates in 27 cells).
- The results do not match those of another computer digit by digit. In 135 replicates computed on Windows
  and on GitHub, the residuals and the p-values of `srmr`, `holm`, `chisq` and `chisq_sb` agreed, and those
  of the other simulated tests differed by .037 at most and by less than .01 on average. The signs of the
  eigenvectors behind the draws depend on the platform, so these are other draws from the same distribution.
- `lavaan=cran` is needed because the default of the workflow is the fork of an earlier study.
- `power.csv` needs the correct models with the same data and N = 500 in the same results directory for
  `reject_adj`.
- The artifact `item-fit-<out>` has the CSV files. `run_chunk.R` divides a chunk among the processes; the
  seeds make the results independent of the division.

## References

- Reise, S. P., Kim, D. S., Mansolf, M., & Widaman, K. F. (2016). Is the bifactor model a better model or is
  it just better at modeling implausible responses? *Multivariate Behavioral Research*, 51(6), 818-838.
