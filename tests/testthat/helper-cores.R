# Simulate a 32-core allocation with a stricter R session limit (issue #16).
# A custom source makes the result independent of the test machine.
local_cran_cores <- function(env = parent.frame()) {
  withr::local_options(list(
    mc.cores = 2L,
    parallelly.availableCores.methods = c("custom", "mc.cores"),
    parallelly.availableCores.custom = function() 32L
  ), .local_envir = env)
  withr::local_envvar(MC_CORES = "2", .local_envir = env)
}

# Restore the future plan that was active when the test started
local_restore_plan <- function(env = parent.frame()) {
  old <- future::plan()
  withr::defer(future::plan(old), envir = env)
}
