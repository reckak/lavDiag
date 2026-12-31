# Developing lavDiag

Tooling, everyday commands, continuous integration and the CRAN release
checklist. Rules for changing the code are in `AGENTS.md`; the structure of the
package is in `dev/architecture.md`.

## Toolchain

- R >= 4.1 is required by `DESCRIPTION`; develop on the current R release.
- lavaan >= 0.7-4 is required by `DESCRIPTION` (`dev/decisions.md`, entry 36).
  `dev/simulations/lavaan-versions/README.md` shows how to run the tests with another
  version of lavaan in a library of its own, without changing the main library.
- Development packages:

  ```r
  install.packages(c("devtools", "roxygen2", "testthat", "rcmdcheck",
                     "usethis", "spelling", "urlchecker"))
  devtools::install_deps(dependencies = TRUE)  # Imports and Suggests of lavDiag
  ```

- Editor settings come from `lavDiag.Rproj`: 2-space indentation, UTF-8,
  LF line endings, trailing whitespace stripped.
- `pandoc` must be on `PATH`: without it `R CMD check` cannot check
  `README.md` and `NEWS.md` (a NOTE) and `urlchecker::url_check()` stops.
  On Windows install it with `winget install --id JohnMacFarlane.Pandoc
  --exact --scope user` (open a new terminal afterwards), or put the copy
  that RStudio ships, in `resources/app/bin/quarto/bin/tools` of its
  installation folder, on `PATH`.

## Everyday commands

Run from the repository root.

| Task | Command |
|---|---|
| Load the package for interactive work | `devtools::load_all()` |
| Regenerate `man/` and `NAMESPACE` | `devtools::document()` |
| Run all tests | `devtools::test()` |
| Run one test file | `devtools::test(filter = "augment")` |
| List slow tests | `devtools::test(filter = "augment", reporter = "slow")` |
| Full check as CRAN runs it | `rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), env = c(MC_CORES = "2"), error_on = "warning")` |
| Spelling | `spelling::spell_check_package()` |
| URLs in docs | `urlchecker::url_check()` |

`--as-cran` also runs the `\donttest{}` examples, as CRAN does.

From a shell: `Rscript -e "devtools::test()"`. On Windows, `Rscript` may not be
on `PATH`; call `bin/x64/Rscript.exe` from the R installation instead. Put
longer code in a script file and run `Rscript file.R`; this avoids quoting
problems in PowerShell. To save the output of a run from PowerShell, use
`cmd /c "Rscript file.R > out.txt 2>&1"`, because PowerShell turns R's stderr
lines into error records.

`.claude/settings.json` lets Claude Code run the read-only git and gh commands
and the exact `Rscript -e` one-liners for `document()`, `test()`, spelling and
`rcmdcheck` from the table above without asking. The rules match only the
command as written, with `Rscript` found on `PATH`; anything else still asks.

### Time of the tests

The limits and the rules for new tests are in `AGENTS.md`, section "Tests".

- `devtools::test(reporter = "slow")` lists every test that takes more than half a
  second; with `filter =` for one file only.
- Set the environment variable `NOT_CRAN=false` before R starts to run the selection
  that CRAN runs (`skip_on_cran()` is then active). A local `rcmdcheck` does this as
  well, CI and `devtools::test()` run all tests.
- Set `TESTTHAT_PARALLEL=true` and `TESTTHAT_CPUS=4` to run the test files side by
  side. The files run in separate R processes, so no test may depend on another
  file. Install lavDiag first if tests start workers (see below). CI
  does the same with 3 processes; `DESCRIPTION` has no such setting, so that CRAN
  runs one file after another.

Time of all tests, added up over the files (2026-12-28, 12-core Windows computer, five or six
files at a time, so the times of a single run are shorter):

| Tests | before the reduction | after |
|---|---|---|
| all tests | 1253 s (294 tests) | 780 s (286 tests) |
| selection for CRAN | 471 s | 135 s |

### CPU limits: reproducing CRAN

CRAN's check machines set `MC_CORES=2`. parallelly then reports 2 available
cores and refuses to start a local cluster that would load them far above that
(the error that got lavDiag archived, issue #16). `R CMD check --as-cran` alone
is not enough: it sets `_R_CHECK_LIMIT_CORES_=TRUE`, which makes
`parallelly::availableCores()` return 2 but does not trigger the refusal. On a
12-core machine, a plain `--as-cran` check passes with 11 workers, while the
same code fails as soon as `MC_CORES=2` is set. Always pass
`env = c(MC_CORES = "2")` to `rcmdcheck()`, or set `MC_CORES=2` before
`devtools::test()` when testing parallel code.

GitHub runners have only 2 to 4 cores, so even with `MC_CORES=2` CI cannot show
the overuse that a 32-core CRAN machine shows. The tests for parallel code must
therefore check the chosen number of workers directly, not only that the code
runs. `local_cran_cores()` in `tests/testthat/helper-cores.R` simulates the
CRAN limit on any computer. It selects the `custom` and `mc.cores` sources
in parallelly, supplies 32 through `parallelly.availableCores.custom` and
sets `mc.cores = 2` and `MC_CORES=2` for one test. It also resets the `min`,
`omit` and `max` options of `parallelly::availableCores()`, so the simulation does
not depend on settings such as `R_PARALLELLY_AVAILABLECORES_MAX` (issue #38).
Use it in every test that needs a known number of cores; `mc.cores` alone is not
enough. A separate regression test
checks the package functions for direct calls to `detectCores()`. Keep mocks
in lavDiag, including `.fs_predict()` for calls to `lavaan::lavPredict()`.
To check that a code path
starts no local workers at all, mock `.n_local_workers()` to throw an error
(see `test-prepare.R`); for `factor_scores()`, which starts its own cluster
instead of a `future` plan, also mock `.fs_start_cluster()` (see
`test-factor_scores.R`).

### Time of the examples

`R CMD check` lists every example that takes more than 5 seconds of CPU or elapsed
time. In a local check with `--as-cran` this is a NOTE; in CI the list is only in the
log and the status stays OK. The check times the first pass only, which leaves out
`\donttest{}`. CRAN also runs the second pass (`--run-donttest`), but without a report
of the times.

- Keep the main calls of a function in the first pass and put slower or secondary
  calls in `\donttest{}`.
- Put every interactive plot (`ggiraph`) in `\donttest{}`. The first one on a new
  Windows machine waits two to three seconds, and this time counts for the example
  that draws it.
- Aim for at most 1.3 seconds of elapsed time. Where R uses OpenBLAS with several threads,
  the CPU time can be four times as long (see below). The log of CI does not show this,
  because CI uses one thread.
- To see the times of all examples, add `"_R_CHECK_EXAMPLE_TIMING_THRESHOLD_" = "0"` to
  `env` in the `rcmdcheck()` command above.

R on Ubuntu uses OpenBLAS for matrix algebra, by default with one thread per core. This
does not help for models of this size and multiplies the CPU time, so CI sets
`OPENBLAS_NUM_THREADS=1`. lavDiag itself has no compiled code that could start threads,
and its examples start no further processes. If the CPU time of the examples in the log
of CI is clearly above their elapsed time, look for a function that starts workers.
Measured on 2026-12-31 on Ubuntu runners with 4 cores, over all examples with and
without `\donttest{}`:

- By default the CPU time was up to 4.0 times the elapsed time. With
  `OPENBLAS_NUM_THREADS=1` the two were equal (ratio 0.99 to 1.01), and the first pass was
  faster (for example 14.2 instead of 17.0 seconds).
- `lavaan::cfa()` alone, without lavDiag, had the same ratio of 4.0.
- The list of processes, read every 0.05 seconds, never had more than one R process.

`R CMD check` can also report a high ratio of CPU to elapsed time
(`_R_CHECK_EXAMPLE_TIMING_CPU_TO_ELAPSED_THRESHOLD_`), but `--as-cran` does not switch
this on. The scripts that CRAN publishes for its regular checks use the limit 2.5 and also
set `OPENBLAS_NUM_THREADS` to 1 (`check_CRAN_regular.Renviron` and `check_CRAN_regular.R` in
the R-dev-web repository, read on 2026-12-31).

### Parallel code and `load_all()`

Parallel workers are separate R processes. They load the *installed* lavDiag,
not the code loaded with `devtools::load_all()`. If lavDiag is not installed,
workers fail with "there is no package called 'lavDiag'". If an older version
is installed, workers silently run the old code. Before testing a parallel code
path, run `devtools::install()`, or pass `plan = "sequential"`.
`R CMD check` installs the package itself, so it is not affected.

`factor_scores()` is the exception: its workers run lavaan's code only
(`lavaan::lavPredict(parallel = )`), so they do not need lavDiag. Which kind
of workers it uses depends on the platform: forked processes where
`parallelly::supportsMulticore()` is `TRUE` (Linux and macOS outside RStudio),
a PSOCK cluster elsewhere (Windows, RStudio). A local run therefore exercises
one of the two paths only; CI covers the other one (the tests with
`workers = 2` are skipped on CRAN, not on CI).

## Continuous integration

- `.github/workflows/R-CMD-check.yaml` runs `R CMD check --as-cran` with
  `MC_CORES=2` and `OPENBLAS_NUM_THREADS=1` (see "Time of the examples") on every push
  to `main` and on every pull request: Ubuntu
  (R devel, release, oldrel-1) and Windows (release). It runs all
  tests, three test files at a time (`TESTTHAT_PARALLEL`, `TESTTHAT_CPUS`). A pull
  request should be green before it is merged.
- `.github/workflows/macos-check.yaml` runs the same check on macOS (release)
  every Monday on `main`, and manually from the Actions tab or with
  `gh workflow run macos-check.yaml --ref <branch>`. Run it by hand for a change
  that may behave differently on macOS (numerical tolerances on arm64, parallel
  code). It is not part of the pull request checks because GitHub often has no free
  macOS runner: the job then ends as `cancelled` without any step, which says
  nothing about the package; start it again. GitHub switches the weekly run off
  after 60 days without activity in the repository.
- `.github/workflows/rhub.yaml` runs R-hub checks on more platforms. It starts
  only manually (`rhub::rhub_check()` or from the Actions tab); the maintainer
  decides when.

## Releasing to CRAN

lavDiag 0.1.0 was archived on 2026-05-15 for using more CPU cores than allowed.
A resubmission is a new version reviewed by CRAN like a new package, and the
check reports the archival in a NOTE. Steps (`usethis::use_release_issue()`
can turn them into a GitHub issue):

1. Fix the blocking problems in `dev/architecture.md` (Known issues), at
   least issue #16, with regression tests.
2. Bump the version: `usethis::use_version("patch")` (0.1.1) or `"minor"`.
3. Update `NEWS.md`. Update `README.md` if installation instructions changed.
4. Update `cran-comments.md`: say that this is a resubmission of a package
   archived on 2026-05-15 for using more than 2 cores, how the problem was
   fixed, the test environments and the check results.
5. `devtools::document()`, `spelling::spell_check_package()`,
   `urlchecker::url_check()`.
6. Build the source archive with the release version of R. Check the file
   list for local artifacts such as `tests/testthat/Rplots.pdf`. Run
   `rcmdcheck` with `--as-cran` and `MC_CORES=2` and check the same archive
   on R-devel including the manuals. Resolve any errors or warnings and
   explain all NOTEs (the archival NOTE is expected).
7. CI green on all platforms, including a run of `macos-check.yaml` on the
   commit to be released. Then `devtools::check_win_devel()` and
   `rhub::rhub_check()`; both send results by e-mail to the maintainer.
8. The maintainer submits with `devtools::submit_cran()` and confirms the
   e-mail from CRAN.
9. After acceptance: `usethis::use_github_release()` (tags the release and
   removes `CRAN-SUBMISSION`), then `usethis::use_dev_version()`.

Steps 7 and 8 send the package to external services; agents prepare them but
the maintainer runs them.
