# Simulate a CRAN check machine (issue #16): the hardware has many CPU cores
# (parallel::detectCores() = 32) but only 2 are available to the R process
# (mc.cores = 2, as set by MC_CORES=2 on CRAN). Local test machines and CI
# runners have too few cores to show CPU overuse otherwise.
local_cran_cores <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(
    detectCores = function(...) 32L,
    .package = "parallel",
    .env = env
  )
  withr::local_options(mc.cores = 2L, .local_envir = env)
  withr::local_envvar(MC_CORES = "2", .local_envir = env)
}

# Restore the future plan that was active when the test started
local_restore_plan <- function(env = parent.frame()) {
  old <- future::plan()
  withr::defer(future::plan(old), envir = env)
}
