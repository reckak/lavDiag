# The test of item_fit() with Q1 (item_fit_q1.R) for any model, also for those that item_fit() tests without a second
# fit. The arguments are those of item_fit().
q1_run <- function(fit, n_sim = NULL, n_bins = 10L, n_draws = 5L, p_adjust = "holm", seed = 1, plan = "sequential",
                   workers = NULL, verbose = FALSE) {
  info <- model_info(fit)
  data <- .item_fit_data(fit, info)
  .item_fit_q1(
    fit, info, data, .item_fit_params(fit, info, data), .ordinal_scores(fit, info)[info$ov_ordinal],
    n_sim = n_sim, n_bins = n_bins, n_draws = n_draws, p_adjust = p_adjust, seed = seed, plan = plan,
    workers = workers, cluster = NULL, progress = FALSE, vmsg = function(...) if (verbose) message(...)
  )
}
