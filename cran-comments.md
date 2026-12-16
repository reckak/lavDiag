## Resubmission of an archived package

lavDiag 0.1.0 was archived on 2026-05-15 for a policy violation: it attempted
to use all CPU cores. It started `parallel::detectCores() - 1` local workers,
so on the check machines with 2 available cores the examples run with
`--run-donttest` and the tests failed when 'parallelly' refused to start 31
workers.

This version (0.2.0) fixes the problem:

* lavDiag no longer calls `parallel::detectCores()`. The number of local
  workers is at most `parallelly::availableCores()`, which respects
  `mc.cores`/`MC_CORES`, `_R_CHECK_LIMIT_CORES_`, job schedulers and cgroups.
  The default is `parallelly::availableCores(omit = 1)`, i.e. one worker
  (sequential processing) when 2 cores are available. A larger value passed
  by the user is reduced to `parallelly::availableCores()` with a warning.
* A parallel plan set by the user with `future::plan()` is used as is, and
  every change of the plan made by lavDiag is undone on exit.
* Examples and tests run with at most 2 workers; tests that start background
  R processes are skipped on CRAN. Regression tests simulate a machine with
  32 cores and `MC_CORES=2` and check how many workers lavDiag would start.

NEWS.md lists the other changes since 0.1.0.

## Test environments

* Local: Windows 11, R 4.6.2
* GitHub Actions: Ubuntu (R-devel, R-release, R-oldrel-1), Windows
  (R-release) and macOS (R-release)
* R-hub: Ubuntu 26.04 (R-devel), Windows Server 2022 (R-devel) and macOS 26
  on arm64 (R-devel)

All checks were run with `R CMD check --as-cran`; the local and GitHub Actions
checks also with `MC_CORES=2`. The R-hub checks gave no NOTEs; they skip the
CRAN incoming feasibility check.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE

  New submission. Package was archived on CRAN.

  This is the resubmission of the archived package described above.
