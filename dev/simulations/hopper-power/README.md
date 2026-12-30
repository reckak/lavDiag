# Largest residual or envelope: power of the tests behind `hopper_plot()`

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: complete (2026-12-30).** The numbers below come from `results_actions/`, the map from `results/`.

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

These are predictions for normal data. In the simulation with normal data, `max` was on average .025 lower
than here and `env15` .045 lower (at most .05 and .11).

## Results

### Level: share of the correct models that are rejected

Nominal level .05, 2000 replicates per row, standard error at most .005 for a rate up to .05
(`results_actions/level.csv`, also with `env5`).

| Data | Model | N | `max` | `env15` | `minp` | `either` | `either_2` | `srmr` | `maxz` | `holm` | `chisq` | `chisq_sb` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| normal | `one10` | 200 | .043 | .037 | .042 | .071 | .035 | .028 | .059 | .032 | .064 | - |
| normal | `one10` | 500 | .050 | .049 | .042 | .082 | .035 | .046 | .051 | .043 | .055 | - |
| normal | `one10` | 1000 | .054 | .045 | .045 | .086 | .042 | .049 | .046 | .042 | .052 | - |
| normal | `three9` | 200 | .054 | .049 | .057 | .084 | .046 | .043 | .071 | .042 | .059 | - |
| normal | `three9` | 500 | .046 | .048 | .048 | .077 | .042 | .043 | .054 | .043 | .060 | - |
| normal | `three9` | 1000 | .051 | .052 | .050 | .086 | .044 | .051 | .057 | .046 | .058 | - |
| normal | `three30` | 200 | .040 | .028 | .032 | .050 | .022 | .018 | .074 | .029 | .237 | - |
| normal | `three30` | 500 | .040 | .033 | .034 | .059 | .028 | .037 | .045 | .034 | .103 | - |
| normal | `three30` | 1000 | .050 | .046 | .047 | .074 | .040 | .040 | .053 | .046 | .077 | - |
| heavy | `one10` | 200 | .014 | .005 | .007 | .018 | .005 | .004 | .026 | .128 | .419 | .020 |
| heavy | `one10` | 500 | .033 | .016 | .020 | .043 | .018 | .010 | .042 | .085 | .172 | .020 |
| heavy | `one10` | 1000 | .046 | .029 | .038 | .064 | .032 | .025 | .048 | .075 | .092 | .030 |
| heavy | `three9` | 200 | .022 | .013 | .016 | .030 | .011 | .006 | .033 | .011 | .345 | .144 |
| heavy | `three9` | 500 | .034 | .032 | .032 | .056 | .024 | .026 | .042 | .022 | .146 | .075 |
| heavy | `three9` | 1000 | .042 | .029 | .037 | .062 | .033 | .026 | .046 | .030 | .082 | .050 |
| heavy | `three30` | 200 | .004 | .000 | .002 | .004 | .000 | .000 | .013 | .005 | 1.000 | .000 |
| heavy | `three30` | 500 | .013 | .007 | .010 | .016 | .007 | .001 | .024 | .008 | .969 | .000 |
| heavy | `three30` | 1000 | .028 | .016 | .019 | .035 | .013 | .006 | .037 | .015 | .598 | .000 |
| ord | `one10` | 200 | .032 | .039 | .036 | .059 | .031 | .034 | .071 | .067 | .042 | - |
| ord | `one10` | 500 | .054 | .039 | .042 | .075 | .036 | .046 | .066 | .064 | .048 | - |
| ord | `one10` | 1000 | .032 | .042 | .036 | .064 | .028 | .040 | .050 | .046 | .041 | - |
| ord | `three9` | 200 | .035 | .040 | .035 | .062 | .028 | .043 | .077 | .068 | .053 | - |
| ord | `three9` | 500 | .036 | .040 | .042 | .066 | .034 | .035 | .052 | .048 | .042 | - |
| ord | `three9` | 1000 | .048 | .046 | .053 | .078 | .043 | .046 | .056 | .050 | .051 | - |
| ord | `three30` | 200 | .037 | .026 | .032 | .053 | .024 | .021 | .132 | .123 | .032 | - |
| ord | `three30` | 500 | .040 | .042 | .039 | .066 | .034 | .035 | .086 | .081 | .043 | - |
| ord | `three30` | 1000 | .048 | .044 | .046 | .075 | .038 | .035 | .062 | .059 | .048 | - |

- `max` and `env15` hold the level in all 27 cells (at most .054 and .052). With heavy tails they are
  conservative, most of all in `three30` (at most .028 and .016). `minp` holds it as well (at most .057).
- Looking at both p-values and reporting whichever is significant (`either`) rejects up to .086 of the
  correct models. With .025 for each (`either_2`) it is at most .046.
- `holm` rejects too often in some cells: up to .123 in `three30` with ordinal data and N = 200, and .075 to
  .128 in `one10` with heavy tails. A filled point of `hopper_plot()` is then not evidence at the level .05.
- The chi-square test of MLR (Yuan-Bentler) rejects up to all correct models with heavy tails; the one of
  Satorra and Bentler rejects none in `three30`. In `three30` with normal data the standard test rejects
  .237 at N = 200 and .077 at N = 1000.

### Power: share of the misspecified models that are rejected

N = 500, 1000 replicates per row, standard error at most .016 (`results_actions/power.csv`, with the rates at
the same actual level in `reject_adj`; differences between tests with standard errors in `paired.csv`).

| Data | Model | Scenario | `max` | `env15` | `minp` | `either` | `either_2` | `srmr` | `maxz` | `holm` | `chisq` | `chisq_sb` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| normal | `one10` | `single` | .507 | .377 | .458 | .549 | .444 | .310 | .296 | .289 | .230 | - |
| normal | `one10` | `factor` | .437 | .531 | .535 | .631 | .502 | .595 | .522 | .500 | .628 | - |
| normal | `one10` | `method` | .192 | .592 | .532 | .632 | .515 | .672 | .340 | .310 | .731 | - |
| normal | `three9` | `single` | .428 | .301 | .400 | .460 | .376 | .230 | .307 | .282 | .333 | - |
| normal | `three9` | `cross` | .181 | .569 | .501 | .597 | .462 | .603 | .432 | .383 | .593 | - |
| normal | `three9` | `method` | .449 | .393 | .436 | .532 | .411 | .383 | .285 | .235 | .547 | - |
| normal | `three30` | `single` | .437 | .324 | .402 | .459 | .383 | .050 | .348 | .323 | .265 | - |
| normal | `three30` | `cross` | .341 | .591 | .528 | .631 | .484 | .708 | .541 | .505 | .484 | - |
| normal | `three30` | `factor` | .043 | .054 | .049 | .078 | .038 | .231 | .845 | .812 | .949 | - |
| normal | `three30` | `method` | .159 | .364 | .314 | .406 | .272 | .792 | .402 | .339 | 1.000 | - |
| heavy | `one10` | `single` | .142 | .075 | .114 | .165 | .090 | .043 | .066 | .098 | .239 | .055 |
| heavy | `one10` | `factor` | .100 | .093 | .090 | .158 | .075 | .085 | .125 | .155 | .418 | .152 |
| heavy | `one10` | `method` | .069 | .107 | .090 | .150 | .077 | .116 | .126 | .215 | .445 | .194 |
| heavy | `three9` | `single` | .112 | .058 | .078 | .129 | .062 | .039 | .075 | .056 | .274 | .151 |
| heavy | `three9` | `cross` | .071 | .134 | .108 | .171 | .091 | .128 | .145 | .062 | .387 | .253 |
| heavy | `three9` | `method` | .123 | .098 | .109 | .164 | .095 | .087 | .090 | .064 | .351 | .234 |
| heavy | `three30` | `single` | .042 | .021 | .029 | .044 | .020 | .000 | .051 | .038 | .976 | .000 |
| heavy | `three30` | `cross` | .039 | .026 | .027 | .053 | .019 | .025 | .086 | .034 | .988 | .000 |
| heavy | `three30` | `factor` | .019 | .009 | .014 | .021 | .009 | .004 | .166 | .004 | .998 | .000 |
| heavy | `three30` | `method` | .030 | .012 | .025 | .035 | .009 | .030 | .073 | .013 | 1.000 | .000 |
| ord | `one10` | `single` | .281 | .207 | .244 | .329 | .226 | .181 | .197 | .196 | .168 | - |
| ord | `one10` | `factor` | .173 | .289 | .265 | .344 | .234 | .322 | .267 | .262 | .357 | - |
| ord | `one10` | `method` | .135 | .338 | .296 | .378 | .278 | .387 | .210 | .204 | .431 | - |
| ord | `three9` | `single` | .287 | .201 | .263 | .341 | .246 | .177 | .239 | .228 | .187 | - |
| ord | `three9` | `cross` | .159 | .359 | .310 | .403 | .274 | .395 | .277 | .262 | .432 | - |
| ord | `three9` | `method` | .280 | .274 | .290 | .376 | .269 | .274 | .234 | .230 | .293 | - |
| ord | `three30` | `single` | .255 | .193 | .238 | .297 | .219 | .050 | .256 | .246 | .069 | - |
| ord | `three30` | `cross` | .165 | .353 | .304 | .406 | .269 | .494 | .332 | .327 | .550 | - |
| ord | `three30` | `factor` | .051 | .068 | .059 | .097 | .051 | .197 | .357 | .346 | .369 | - |
| ord | `three30` | `method` | .130 | .311 | .266 | .356 | .235 | .637 | .279 | .271 | .722 | - |

- **One omitted residual covariance:** `max` has more power than `env15` in all nine cells, by .11 to .13 with
  normal and by .06 to .09 with ordinal data.
- **Misfit spread over many pairs:** `env15` has more power, by .21 to .40 with normal and .18 to .20 with
  ordinal data for the cross-loadings and the method factor in `one10` and `three30`, and by .09 and .12 for the
  omitted factor in `one10`.
- **Exceptions:** for the method factor of three items in `three9` the misfit is concentrated in a few pairs, and
  `max` is as good or better (.449 against .393 with normal data). An omitted factor in `three30` is found by
  neither (at most .07). The tests of standardized residuals (`maxz`, `holm`) and `chisq` find it with normal data
  in .81 to .95 of the datasets.
- **One test for both situations:** `minp` is never more than .07 below the better of `max` and `env15`, and up
  to .34 above the worse. `either_2` is up to .11 below the better one and never more than .05 below `minp`.
  `env5` is up to .17 below the better one.
- `srmr` has the most power of the tests of raw residuals for most kinds of spread misfit, but finds a single
  omitted covariance in `three30` in only .05 of the datasets, and it does not show where the misfit is.
- With heavy tails, `max` and `env15` have little power (at most .14). The high rates of `chisq` there are not
  power, because it also rejects the correct models.
- When `env15` rejects a model with one omitted covariance (normal data), the largest residual is above the band in
  .77 to .87 of the datasets; with cross-loadings or a method factor in `one10` and `three30` it is in only .06 to
  .25 (`ranks.csv`). The points above the band are then at higher ranks.

### Limitations

- Power at N = 500 only, with one size per scenario. The sizes were chosen so that the tests can differ; they are
  not estimates of what is common in practice. Which test is better depends on the kind of misfit, not on its size
  alone (`results/map.csv` has other sizes).
- Heavy tails are of one kind (a contaminated normal distribution). Skewed data, missing data and several
  groups were not simulated.
- All tests use the robust reference. The normal-theory reference was not compared.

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
- Time: 1 hour 28 minutes for the stored run (16 hours of time inside the replicates).
- Trial run: 52636580320, 20 replicates in 27 cells.
- The results do not match those of another computer digit by digit. In 135 replicates computed on Windows
  and on GitHub, the residuals and the p-values of `srmr`, `holm`, `chisq` and `chisq_sb` agreed, and those
  of the other simulated tests differed by .037 at most and by less than .01 on average. The signs of the
  eigenvectors behind the draws depend on the platform, so these are other draws from the same distribution.
- `lavaan=cran` is needed because the default of the workflow is the fork of an earlier study.
- `power.csv` needs the correct models with the same data and N = 500 in the same results directory for
  `reject_adj`.
- The artifact `item-fit-<out>` has the CSV files. `run_chunk.R` divides a chunk among the processes; the
  seeds make the results independent of the division.

## Stored results

- `results_actions/`: GitHub Actions run 52638115339 of 2026-12-29 and 2026-12-30 (UTC), commit 47a0458, R 4.6.2,
  lavaan 0.7-4, 1999 draws. All 84000 replicates are there; one did not converge (`three9`, heavy tails, N = 200)
  and none failed. 123 solutions were improper and were kept, 100 of them in that cell (`runs.csv`).
- `results/map.csv`: computed on Windows.
- Tracked: the scripts, the README and the CSV files. The files of single chunks were only artifacts of the run.

## References

- Reise, S. P., Kim, D. S., Mansolf, M., & Widaman, K. F. (2016). Is the bifactor model a better model or is
  it just better at modeling implausible responses? *Multivariate Behavioral Research*, 51(6), 818-838.
