# Versions of lavaan that lavDiag works with

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

lavDiag was developed and tested with lavaan 0.7-4, and `DESCRIPTION` named no minimum
version of lavaan. This study runs the package with older versions. Its result is the
requirement `lavaan (>= 0.7-4)` (`dev/decisions.md`, entry 36).

## Question

Which is the oldest version of lavaan with which lavDiag works, and what fails with older
ones?

## Design

- **Versions.** lavaan 0.6-19, 0.6-20, 0.6-21, 0.7-2, 0.7-3 and 0.7-4: the last six
  releases on CRAN (0.7-2 was the first of the 0.7 series there).
- **Tests.** The whole test suite with `devtools::test()`, which also runs the tests that
  are skipped on CRAN (`run_tests.R`).
- **Calls.** Every exported function on eight fits, 175 calls per version, without parallel
  workers (`smoke.R`). The fits are the three-factor model of the Holzinger and Swineford
  data with ML, MLR, two groups and FIML, and the fixtures `.fit_ord()`, `.fit_mixed()`
  (delta and theta) and `.fit_mixed_mg()`. Recorded for each call: whether it runs, its
  error and warnings, and a digest of the result (the sum of the absolute finite numbers in
  it). 21 of the calls stop with lavaan 0.7-4 too; these are refusals by design, such as a
  reference for a model without degrees of freedom. The other 154 are compared.
- **Probes.** Direct calls of lavaan for what lavDiag reads from it (`probes.R`).
- **Patched references.** `probe_patched.R` replaces, in memory only, the two calls that
  older versions of lavaan do not accept, and runs `resid_reference()` for ten fits. It
  shows what else would be needed to support older versions by code.
- **Separation.** Each version of lavaan is in a library of its own, outside the
  repository, together with lavDiag installed from the tested source, so that parallel
  workers load the tested lavDiag and the tested lavaan. `R_LIBS` puts this library first
  for the whole process tree. The lavaan and the lavDiag of the main library are not
  changed.

## Results

### Tests

From `results/tests.csv`; the tests and messages are in `results/tests_<version>.csv` and
`results/failures_<version>.txt`.

| lavaan | On CRAN | Tests | With a failure or an error | Failed expectations | Skipped |
|---|---|---|---|---|---|
| 0.6-19 | 2024-09-26 | 270 | 128 | 103 | 4 |
| 0.6-20 | 2025-09-21 | 270 | 127 | 100 | 4 |
| 0.6-21 | 2025-12-21 | 270 | 127 | 100 | 4 |
| 0.7-2 | 2026-07-16 | 270 | 110 | 78 | 4 |
| 0.7-3 | 2026-10-08 | 270 | 1 | 0 | 4 |
| 0.7-4 | 2026-12-05 | 270 | 0 | 0 | 0 |

With lavaan 0.7-4 all 3497 expectations pass without a warning.

### Calls

From `results/smoke_compare.txt` (all calls: `results/smoke.csv`). Of the 154 calls that
work with lavaan 0.7-4:

| lavaan | Stop with an error | Work, but with another digest |
|---|---|---|
| 0.6-19, 0.6-20, 0.6-21 | 41 | 35 |
| 0.7-2 | 38 | 32 |
| 0.7-3 | 0 | 0 |

"Another digest" is a relative difference above 1e-6.

### What fails, and why

1. **No reference before lavaan 0.7-3.** `.resid_ref_parts()` reads
   `lavaan::lavTech(fit, "constraints.nullspace")`, which exists from lavaan 0.7-3
   (`results/probes_<version>.log`, part 2). With older versions, `hopper_plot(reference = )`,
   `resid_qq(reference = )` and `resid_reference()` stop for every model: these are the 38
   calls that stop with lavaan 0.7-2. In the tests, 162 of the 183 failures and errors with
   lavaan 0.7-2 name this item in their own message (`results/tests.csv`); all 110 tests
   are in the six test files of the references.
2. **`lavResiduals(h1_acov = )`.** `.resid_acov_check_se()` passes this argument. lavaan 0.6
   calls it `h1.acov` and stops with "unused argument" (`probes_<version>.log`, part 1).
   The old name works in all six versions with the same result. The tests never reach this
   call with lavaan 0.6, because cause 1 comes first.
3. **Factor scores of ordinal indicators, lavaan 0.6.** `lavaan::lavPredict()` returns no
   standard errors for them (`probes_<version>.log`, part 3). `factor_scores(se = TRUE)`
   returns `NA`, and the default rule for extreme scores falls back to `"mad"` with a
   warning, so that other cases are re-scored: 110 instead of 170 of 301 in one test
   (`failures_0.6-21.txt`, `test-item_data.R`). `item_data()` and `augment()` then give
   other numbers for models with ordinal indicators (`smoke_compare.txt`).
4. **Residuals of mixed models, lavaan 0.6.** `lavaan::lavResiduals()` returns no standard
   errors for models with ordinal and continuous indicators together
   (`probes_<version>.log`, part 4), so that `resid_qq()` stops for them: the three
   further calls that stop with lavaan 0.6. `resid_corrplot()` stops for a fit with
   bootstrap standard errors (`failures_0.6-21.txt`, `test-resid_corrplot.R`).
5. **Parallel scoring.** `lavaan::lavPredict()` has the arguments `parallel`, `ncpus` and
   `cl` from the 0.7 series only (`probes_<version>.log`, part 3). At the tested commit,
   `factor_scores()` handled this with a warning and scored sequentially.
6. **Estimates of lavaan itself.** For `.fit_mixed()`, the estimates of lavaan 0.7-2 and
   older differ from those of 0.7-3 and 0.7-4: the third loading is 1.124331 against
   1.118941, its standard error 0.355362 against 0.368230. Those of 0.7-3 and 0.7-4 are
   equal in all digits shown, and so are those of the continuous model in all six versions
   (`probes_<version>.log`, part 6). This explains the digests that differ with lavaan
   0.7-2.
7. **The one error with lavaan 0.7-3.** The test "small residuals are not divided by their
   standard error, as in lavaan" fits the three-factor model to the data divided by 100.
   This fit converges with lavaan 0.7-4 only (`probes_<version>.log`, part 5), and
   `resid_cor()` rejects a fit that did not converge, as it should. No function of the
   package fails with lavaan 0.7-3.
8. **Skipped tests.** Four tests of `plausible_values()` compare its draws with
   `lavaan::lavPredict(method = "EAP")`, which only lavaan 0.7-4 has
   (`probes_<version>.log`, part 3). At the tested commit the tests skipped themselves
   where it was missing.
   `plausible_values()` does not use this method.

### Supporting older versions by code

`probe_patched.R` takes the null space of the constraints from the internal slot
`fit@Model@eq.constraints.K` where `lavTech()` does not have it, and passes `h1.acov`.
Sums of the absolute numbers of the table of `resid_reference(reference = "robust")`, from
`results/probe_patched_<version>.log`:

| Fit | lavaan 0.7-4 | lavaan 0.7-2, patched | lavaan 0.6-21, patched |
|---|---|---|---|
| Three factors, ML (`hs_ml`) | 124.4510475 | 124.4510475 | 124.4510475 |
| Two groups, equal loadings (`hs_mg_eq`) | 252.4834344 | 252.4834344 | error: the standard errors differ from those of lavaan |
| Two labelled equality constraints (`hs_eq`) | 124.5438599 | 124.5511882 | 124.5511882 |
| FIML (`hs_fiml`) | 124.7912957 | 124.7912957 | 124.4616828 |
| Ordinal and continuous (`mixed`) | 133.3863209 | 132.4795882 | error: lavaan reports no standard errors |

So two renamed calls are not enough. With lavaan 0.6-21 a model with equal loadings fails
the comparison with lavaan, the reference of a FIML fit has other values, and mixed models
have no reference. With lavaan 0.7-2 one model with equality constraints differs in the
fifth digit; the difference of the mixed model follows from cause 6.

## Limitations

- One computer and R 4.6.2 only. Versions of lavaan before 0.6-19 and development versions
  between the releases were not run.
- `R CMD check` and the examples were not run with the older versions.
- The digest of a call is one number. It shows that results differ, not where.
- The patched probe was not followed up: why the model with two labelled equality
  constraints differs with lavaan 0.7-2, and which of the two values of the FIML fit with
  lavaan 0.6-21 is right, is not known.
- The four skipped tests mean that the draws of `plausible_values()` were not compared
  with lavaan's EAP scores under lavaan 0.7-3.

## Files

| File | Contents |
|---|---|
| `install_lavaan.R` | installs one version of lavaan from CRAN into a library of its own |
| `run_tests.R` | the test suite with the lavaan of a library |
| `smoke.R` | the 175 calls |
| `probes.R` | the direct calls of lavaan |
| `probe_patched.R` | the references with the two patches in memory |
| `summarise.R` | writes the files below from the output of `run_tests.R` and `smoke.R` |
| `results/tests.csv` | one row per version: the table above, the warnings, the expectations that ran, and the failures and errors that name `constraints.nullspace` |
| `results/tests_<version>.csv` | one row per test: `file`, `test`, `nb` (expectations), `failed`, `skipped`, `error`, `warning`, `real` (seconds) |
| `results/failures_<version>.txt` | failures, errors and skips with their messages; the distinct warnings with their number |
| `results/smoke.csv` | one row per call and version: `status`, `digest`, `error`, `warning` |
| `results/smoke_compare.txt` | each version against 0.7-4: the calls that stop, the digests that differ, the additional warnings |
| `results/probes_<version>.log` | output of `probes.R` |
| `results/probe_patched_<version>.log` | output of `probe_patched.R` for 0.6-21, 0.7-2 and 0.7-4 |

All of them are tracked in git. The libraries, the copies of the source and the raw output
(`results.rds`, `details.rds`, `smoke.rds` and the console output, which contains paths of
the machine) are not.

## Running the study

From the repository root. `<lib>`, `<src>` and `<out>` are directories outside the
repository. Do not install anything into a library that R uses already: `install_lavaan.R`
refuses that, and the commands below install lavDiag into the new libraries only.

```sh
for v in 0.6-19 0.6-20 0.6-21 0.7-2 0.7-3; do
  Rscript dev/simulations/lavaan-versions/install_lavaan.R $v <lib>/$v
done
mkdir -p <lib>/0.7-4     # empty: the lavaan of the main library, 0.7-4 in the stored run

for v in 0.6-19 0.6-20 0.6-21 0.7-2 0.7-3 0.7-4; do
  # a copy of the tested source in a directory named lavDiag, installed into the library
  mkdir -p <src>/$v/lavDiag
  git archive <commit> | tar -x -C <src>/$v/lavDiag
  R_LIBS=<lib>/$v R CMD INSTALL --no-docs --library=<lib>/$v <src>/$v/lavDiag

  R_LIBS=<lib>/$v Rscript --vanilla dev/simulations/lavaan-versions/run_tests.R \
    <src>/$v/lavDiag <out>/$v > <out>/$v.log 2>&1
  R_LIBS=<lib>/$v Rscript --vanilla dev/simulations/lavaan-versions/smoke.R <out>/$v/smoke.rds
  R_LIBS=<lib>/$v Rscript --vanilla dev/simulations/lavaan-versions/probes.R \
    > dev/simulations/lavaan-versions/results/probes_$v.log
done
for v in 0.6-21 0.7-2 0.7-4; do
  R_LIBS=<lib>/$v Rscript --vanilla dev/simulations/lavaan-versions/probe_patched.R \
    <out>/$v/patched.rds > dev/simulations/lavaan-versions/results/probe_patched_$v.log
done

Rscript dev/simulations/lavaan-versions/summarise.R <out> dev/simulations/lavaan-versions/results
```

`<out>/$v.log` shows which lavaan and which lavDiag the main process and a parallel worker
loaded. The test suite takes about 20 minutes per version. A version of lavaan that
`DESCRIPTION` does not allow can be tested only with a source that does not require it.
The references draw with fixed seeds.

## Notes on the stored run

- Windows 11, AMD Ryzen 5 5600 (6 physical and 12 logical cores), R 4.6.2. 2026-12-24.
- Tested source: commit `5ceb991` of `main`, before the requirement was added. The pull
  request that adds this study starts from `a96fb68`, which differs from it in comments and
  documentation only. Later changes, after which the study was not repeated:
  - `main` changed the values of `type` in `resid_cor()` and `resid_corrplot()` (pull
    request 56, merged into the pull request of this study).
  - The pull request of this study removed the code for a lavaan without parallel
    scoring and the skips for a lavaan without EAP scores, which causes 5 and 8
    describe (`dev/decisions.md`, entry 37).
- The six test runs ran at the same time, with the smoke runs beside them (18 to 22 minutes
  per test run).
- The tarballs were downloaded with `curl` and installed with the call that is now in
  `install_lavaan.R`; the script was written afterwards and tested with lavaan 0.7-3.
- `probes.R` joins several scripts of the investigation and was run again for the stored
  logs; the probes of the patched references are the logs of the first run.
