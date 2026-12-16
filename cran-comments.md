## Resubmission of an archived package

lavDiag 0.1.0 was archived on 2026-05-15 for a policy violation: it attempted
to use all CPU cores. It started `parallel::detectCores() - 1` local workers,
so on the check machines with 2 available cores the examples run with
`--run-donttest` and the tests failed when 'parallelly' refused to start 31
workers.

Version 0.2.0 addresses the reason for archival.

* lavDiag no longer calls `parallel::detectCores()`. It starts at most
  `parallelly::availableCores()` local workers. This limit respects
  `mc.cores`/`MC_CORES`, `_R_CHECK_LIMIT_CORES_`, job schedulers and cgroups.
  The default is `parallelly::availableCores(omit = 1)`, i.e. one worker
  (sequential processing) when 2 cores are available. A larger value passed
  by the user is reduced to `parallelly::availableCores()` with a warning.
* By default, `item_data()` and `prepare()` reuse a parallel future plan
  supplied by the user. Both require an existing cluster for
  `plan = "cluster"`. They reject worker counts and host names passed as
  `cluster` before scoring. Any plan changed by lavDiag is restored on exit.
* Tests that launch background R processes are skipped on CRAN. Regression
  tests combine a custom 32-core source in 'parallelly' with `MC_CORES=2`
  and `mc.cores = 2`. They verify sequential processing by default and
  a cap of two workers for an explicit request for 64. Tests leave the
  namespaces of 'parallel' and 'lavaan' unchanged.

NEWS.md lists the other changes since 0.1.0.

## Test environments

Local checks used the same source archive on Windows 11 with R 4.6.2
and R-devel (r91071), `--as-cran` and `MC_CORES=2`. The R-devel check
included the PDF and HTML manuals.

GitHub Actions runs `--as-cran` with `MC_CORES=2` on Ubuntu (R-devel,
R-release, R-oldrel-1), Windows (R-release) and macOS (R-release).

An earlier build of 0.2.0 also passed R-devel checks on R-hub (Ubuntu
26.04, Windows Server 2022 and macOS 26 arm64) and on Windows Server 2022
(r91103). R-hub skips incoming feasibility checks.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE

  New submission. Package was archived on CRAN.

  This is the resubmission of the archived package described above.

  On Windows Server 2022 (r91103), the same NOTE also flagged Bengtsson,
  Dancho, Rosseel, Simko and Slowikowski as possible misspellings. These
  are the surnames of authors cited in DESCRIPTION.
