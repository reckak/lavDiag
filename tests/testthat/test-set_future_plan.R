# Regression tests for issue #16: lavDiag was archived on CRAN because it
# started parallel::detectCores() - 1 local workers. The number of workers
# must follow parallelly::availableCores(), which honours mc.cores/MC_CORES.

test_that("default number of workers follows the session limit", {
  local_cran_cores()
  expect_equal(parallelly::availableCores(which = "all")[["custom"]], 32L)
  expect_equal(as.integer(parallelly::availableCores()), 2L)
  expect_equal(.n_local_workers(), 1L)        # availableCores(omit = 1) with 2 cores
})

test_that("local_cran_cores() does not depend on parallelly settings (issue #38)", {
  # parallelly adjusts the detected cores with these options, which the user can
  # also set with R_PARALLELLY_AVAILABLECORES_MAX etc. before R starts
  simulated <- function() {
    local_cran_cores()
    c(machine = parallelly::availableCores(which = "all")[["custom"]],
      session = as.integer(parallelly::availableCores()),
      workers = .n_local_workers())
  }
  settings <- list(
    parallelly.availableCores.max  = 1L,
    parallelly.availableCores.min  = 3L,
    parallelly.availableCores.omit = 1L
  )
  for (name in names(settings)) {
    withr::with_options(settings[name], {
      expect_equal(simulated(), c(machine = 32L, session = 2L, workers = 1L), info = name)
      expect_identical(getOption(name), settings[[name]])   # restored afterwards
    })
  }
})

test_that("lavDiag functions do not query hardware cores directly", {
  ns <- asNamespace("lavDiag")
  functions <- Filter(is.function, mget(ls(ns, all.names = TRUE), ns))
  uses_detect <- vapply(functions, function(f) {
    "detectCores" %in% all.names(body(f))
  }, logical(1))
  expect_length(names(functions)[uses_detect], 0L)
})

test_that("cluster plans reject worker specifications before scoring or changing plans", {
  fit <- .fit_mixed(n = 100)
  local_restore_plan()
  old <- future::plan()
  local_mocked_bindings(factor_scores = function(...) stop("scoring started"))
  for (cl in list(NULL, 2L, c("localhost", "localhost"), list())) {
    expect_error(item_data(fit, plan = "cluster", cluster = cl, verbose = FALSE),
                 "provide a 'cluster' object")
    expect_error(prepare(fit, plan = "cluster", cluster = cl),
                 "provide a 'cluster' object")
    expect_identical(future::plan(), old)
  }
})

test_that("explicit workers are capped at availableCores() with a warning", {
  local_cran_cores()
  expect_warning(n <- .n_local_workers(64), "CPU cores are available")
  expect_equal(n, 2L)
  expect_equal(.n_local_workers(2), 2L)
  expect_equal(.n_local_workers(1), 1L)
  expect_equal(.n_local_workers(0), 1L)
  expect_equal(.n_local_workers(NA), 1L)
  expect_error(.n_local_workers("4"), "single number")
})

test_that("plan = 'auto' starts no workers when only 2 cores are available", {
  local_cran_cores()
  local_restore_plan()
  future::plan(future::sequential)

  reset <- .set_future_plan("auto")
  expect_true(inherits(future::plan(), "sequential"))
  expect_equal(future::nbrOfWorkers(), 1L)
  reset()

  reset <- .set_future_plan("multisession")
  expect_true(inherits(future::plan(), "sequential"))
  reset()
  expect_true(inherits(future::plan(), "sequential"))
})

test_that("plan = 'auto' keeps a parallel plan set by the user", {
  local_cran_cores()
  local_restore_plan()
  # multicore starts no background R processes (it forks per future, or runs
  # sequentially where forking is unavailable), so it is cheap to set here
  future::plan(future::multicore, workers = 2L)
  user_plan <- future::plan()

  reset <- .set_future_plan("auto")
  expect_identical(future::plan(), user_plan)
  reset()
  expect_identical(future::plan(), user_plan)

  # explicit workers override the user's plan for the call, then restore it
  reset <- .set_future_plan("auto", workers = 1)
  expect_true(inherits(future::plan(), "sequential"))
  reset()
  expect_identical(future::plan(), user_plan)

  # 'sequential' and 'none'
  reset <- .set_future_plan("sequential")
  expect_true(inherits(future::plan(), "sequential"))
  reset()
  expect_identical(future::plan(), user_plan)
  reset <- .set_future_plan("none")
  expect_identical(future::plan(), user_plan)
  reset()
  expect_identical(future::plan(), user_plan)
})

test_that(".inner_plan() reuses the current plan", {
  local_restore_plan()
  future::plan(future::sequential)
  expect_equal(.inner_plan(), "sequential")
  future::plan(future::multicore, workers = 2L)
  expect_equal(.inner_plan(), "auto")
})

test_that("plan = 'cluster' uses the supplied cluster", {
  skip_on_cran()  # starts one background R process
  local_restore_plan()
  # No autoStop: its finalizer calls stopCluster() again when `cl` is garbage
  # collected, long after the deferred stopCluster() below has closed the
  # connection. By then a later test's multisession worker can hold the same
  # connection number, and the finalizer closes that worker's connection; the
  # worker's future then fails "for unknown reason while running" (seen on
  # R-devel in test-tidyselect.R).
  cl <- parallelly::makeClusterPSOCK(1L, autoStop = FALSE)
  withr::defer(parallel::stopCluster(cl))

  reset <- .set_future_plan("cluster", cluster = cl)
  expect_true(inherits(future::plan(), "cluster"))
  expect_equal(future::nbrOfWorkers(), 1L)
  reset()
  expect_error(.set_future_plan("cluster"), "provide a 'cluster'")
})
