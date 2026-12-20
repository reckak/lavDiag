# Simulate a 32-core allocation with a stricter R session limit (issue #16).
# A custom source makes the result independent of the test machine. The neutral
# min, omit and max make it independent of the parallelly settings of the user,
# e.g. R_PARALLELLY_AVAILABLECORES_MAX (issue #38). NULL would not do: parallelly
# then looks for the older future.availableCores.* options.
local_cran_cores <- function(env = parent.frame()) {
  # parallelly turns R_PARALLELLY_* variables into options when it is loaded.
  # Load it first, so that the options of the user are restored afterwards.
  loadNamespace("parallelly")
  withr::local_options(list(
    mc.cores = 2L,
    parallelly.availableCores.methods = c("custom", "mc.cores"),
    parallelly.availableCores.custom = function() 32L,
    parallelly.availableCores.min = 1L,
    parallelly.availableCores.omit = 0L,
    parallelly.availableCores.max = Inf
  ), .local_envir = env)
  withr::local_envvar(MC_CORES = "2", .local_envir = env)
}

# Restore the future plan that was active when the test started
local_restore_plan <- function(env = parent.frame()) {
  old <- future::plan()
  withr::defer(future::plan(old), envir = env)
}
