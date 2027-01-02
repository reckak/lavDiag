# Internal helpers of item_fit(), only for the test with Q1, and of item_fit_plot() for its result.
#
# Q1 is temporary. item_fit() uses it for the models that the tests of item_fit_projection.R cannot handle yet
# (`.item_fit_q1_reasons()`). To remove it, delete this file, the branches that call `.item_fit_q1()`,
# `.item_fit_plot_check_n_sim()` and `.item_fit_plot_panel_q1()`, and the texts about Q1 (dev/decisions.md, entry 105).
#
# The method is that of dev/simulations/item-fit-reference/ (dev/decisions.md, entries
# 44 to 46). For item j in a group and one draw of plausible values eta,
#   r_i = y_ij - E(y_j | eta_i),  v_i = Var(y_j | eta_i),
# with the expectation and variance of the fitted model. The cases are ordered by
# E(y_j | eta_i) and divided into bins b of about equal size n_b; with the mean residual
# d_b of a bin and N = sum(n_b)
#   RMSD = sqrt(sum_b (n_b / N) d_b^2),
#   Q1   = sum_b z_b^2,  z_b = d_b / sqrt(sum_{i in b} v_i / n_b^2).

# Number of datasets that are tried for one replicate
.item_fit_max_attempts <- 100L

# Settings of the Gibbs sampler: the defaults of plausible_values()
.item_fit_burnin <- 100L
.item_fit_thin   <- 30L

#' Default number of replicates of item_fit()
#'
#' At least 99, and enough for Holm's correction for `n_items` tests to reject at the level 0.05:
#' with 20 n_items replicates, the smallest possible p-value, 1 / (n_sim + 1), times n_items is
#' below 0.05, so that `p_adjusted < 0.05` can hold. One replicate fewer would give exactly 0.05.
#' @noRd
#' @keywords internal
.item_fit_n_sim <- function(n_items) max(99L, 20L * as.integer(n_items))

# Choice of the test and main function -----------------------------------------------

#' Why a model cannot get the tests "sum" and "max"
#'
#' They look at every latent variable by itself, with its own items.
#'
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @return Character vector with one element per reason; empty if the model can get the tests.
#' @noRd
#' @keywords internal
.item_fit_q1_reasons <- function(par) {
  found <- lapply(par, function(p) {
    loads <- p$L != 0
    items <- rownames(p$L)
    size  <- colSums(loads)
    # Pairs of items of the same latent variable with a residual covariance
    pairs <- which(p$Theta != 0 & upper.tri(p$Theta) & tcrossprod(loads) > 0, arr.ind = TRUE)
    list(loadings = items[rowSums(loads) != 1],
         pairs    = paste(items[pairs[, 1L]], "and", items[pairs[, 2L]], recycle0 = TRUE),
         short    = colnames(p$L)[size > 0 & size < 3])
  })
  text <- c(loadings = "items that do not load on exactly one latent variable",
            pairs    = "correlated residuals of items of the same latent variable",
            short    = "latent variables with fewer than three items")
  out <- vapply(names(text), function(what) {
    who <- unique(unlist(lapply(found, `[[`, what)))
    if (length(who)) paste0(text[[what]], ": ", paste(who, collapse = ", ")) else ""
  }, "")
  unname(out[nzchar(out)])
}

#' Test of all items with Q1 and datasets to which the model is fitted again
#'
#' @param fit,n_sim,n_bins,n_draws,p_adjust,seed,plan,workers,cluster,progress Arguments of item_fit().
#' @param info `model_info(fit)`.
#' @param data Data of the groups (`.item_fit_data()`).
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @param scores Category values of the ordinal items (named list).
#' @param vmsg Function that prints a message if the user wants messages.
#' @return The result of item_fit().
#' @noRd
#' @keywords internal
.item_fit_q1 <- function(fit, info, data, par, scores, n_sim, n_bins, n_draws, p_adjust, seed,
                         plan, workers, cluster, progress, vmsg) {
  spec <- .item_fit_refit_spec(fit, info)
  .item_fit_check_refit(fit, data, spec)

  n_bins  <- as.integer(n_bins)
  n_draws <- as.integer(n_draws)
  n_sim   <- if (is.null(n_sim)) .item_fit_n_sim(ncol(data[[1L]])) else as.integer(n_sim)
  job <- list(par = par, data = data, spec = spec, info = info, scores = scores,
              n_draws = n_draws, n_bins = n_bins)

  reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
  on.exit(reset_plan(), add = TRUE)
  vmsg(sprintf("item_fit(): fitting the model to %d simulated datasets...", n_sim))
  # The observed statistics come first: with a seed, their plausible values are those of
  # plausible_values(fit, n_draws, seed). future_map() derives one random-number stream per
  # replicate from the state that follows, so that the result does not depend on the workers.
  run <- function() {
    list(
      observed   = .item_fit_statistics(data, par, job$scores, n_draws, n_bins),
      replicates = furrr::future_map(seq_len(n_sim), .item_fit_replicate, job = job,
                                     .options = furrr::furrr_options(seed = TRUE),
                                     .progress = progress)
    )
  }
  res <- if (is.null(seed)) run() else withr::with_seed(seed, run())
  observed  <- res$observed
  reference <- do.call(rbind, lapply(res$replicates, `[[`, "q1"))
  redrawn   <- Reduce(`+`, lapply(res$replicates, `[[`, "redrawn"))
  if (sum(redrawn)) {
    vmsg("item_fit(): ", sum(redrawn), " further simulated datasets could not be used and were ",
         "drawn again (", .item_fit_count_text(redrawn), ").")
  }

  p   <- .item_fit_p_values(observed$q1, reference)
  out <- .item_fit_table(
    info, n = observed$n, n_bins = observed$n_bins, rmsd = observed$rmsd, test = "q1",
    statistic = ifelse(is.na(p), NA_real_, observed$q1), p_value = p, p_adjust = p_adjust
  )
  if (anyNA(p)) {
    where <- .item_fit_name_in_group(out$item, out$.gid, info)[is.na(p)]
    rlang::warn(paste0(
      "item_fit(): Q1 is not defined for ", paste(where, collapse = ", "), ", because the model ",
      "leaves the item no residual variance in some bin of cases; `statistic` and the p-values are NA. ",
      "Fewer bins (`n_bins`) make this rarer."
    ))
  }
  attr(out, "lavdiag_item_fit_meta") <- list(
    test        = "q1",
    n_sim       = n_sim,
    n_draws     = n_draws,
    n_bins      = n_bins,
    p_adjust    = p_adjust,
    seed        = seed,
    redrawn     = redrawn,
    n_nonfinite = sum(!is.finite(reference))
  )
  attr(out, "lavdiag_item_fit_bins") <- .item_fit_bin_data(
    observed, lapply(res$replicates, `[[`, "curves"), out$.gid, out$item
  )
  out
}

# Statistics -------------------------------------------------------------------------

#' Expected value and variance of an item given the latent variables
#'
#' As in augment(): ordinal items on the values of their categories.
#'
#' @param par Parameters of the group.
#' @param j Number of the item.
#' @param eta Matrix of latent values, columns in the order of `par$L`.
#' @param scores Category values of an ordinal item.
#' @return `list(mean, var)`, one value per row of `eta`.
#' @noRd
#' @keywords internal
.item_fit_moments <- function(par, j, eta, scores) {
  if (!par$ord[j]) {
    return(list(mean = par$nu[j] + drop(eta %*% par$L[j, ]), var = rep(par$Theta[j, j], nrow(eta))))
  }
  item <- list(tau = par$tau[[j]], nu = par$nu[j], sigma = sqrt(par$Theta[j, j]),
               lambda = stats::setNames(par$L[j, ], colnames(par$L)))
  colnames(eta) <- colnames(par$L)
  p <- .ordinal_predict(item, eta, scores = scores)
  # Sum of squares, never negative by rounding
  list(mean = p$mu, var = rowSums(p$probs * (rep(scores, each = nrow(eta)) - p$mu)^2))
}

#' Mean residuals of one item in bins of cases, for one draw of plausible values
#'
#' @param resid Observed minus expected value of the cases.
#' @param expected Expected value of the cases, which orders them. Equal values share a bin.
#' @param var Var(y | eta) of the cases.
#' @param n_bins Number of bins.
#' @return Matrix with one row per bin that has cases, in increasing order: `bin` (its number, 1 to
#'   `n_bins`), `n` (cases), `expected` and `resid` (means) and `var` (variance of the mean
#'   residual given eta).
#' @noRd
#' @keywords internal
.item_fit_bins <- function(resid, expected, var, n_bins) {
  bin <- ceiling(n_bins * rank(expected, ties.method = "max") / length(resid))
  s   <- unname(rowsum(cbind(1, expected, resid, var), bin))
  cbind(bin = sort(unique(bin)), n = s[, 1L], expected = s[, 2L] / s[, 1L],
        resid = s[, 3L] / s[, 1L], var = s[, 4L] / s[, 1L]^2)
}

#' Statistics of the bins of one draw
#' @param b Result of `.item_fit_bins()`.
#' @return Named vector: number of bins with cases, squared RMSD, Q1.
#' @noRd
#' @keywords internal
.item_fit_summary <- function(b) {
  d2 <- b[, "resid"]^2
  c(n_bins = nrow(b), msd = sum(b[, "n"] / sum(b[, "n"]) * d2), q1 = sum(d2 / b[, "var"]))
}

#' Average of a column of the bins over the draws of plausible values
#'
#' @param b Bins of one item and group, all draws: a matrix or data frame with the column `bin`.
#' @param what Name of the column.
#' @param n_bins Number of bins.
#' @return Vector of the length `n_bins`: the mean over the draws in which the bin has cases, `NA`
#'   for a bin that is empty in all draws.
#' @noRd
#' @keywords internal
.item_fit_curve <- function(b, what, n_bins) {
  bin <- factor(b[, "bin", drop = TRUE], levels = seq_len(n_bins))
  as.vector(tapply(b[, what, drop = TRUE], bin, mean))
}

#' Statistics of all items of a dataset, pooled over the draws of plausible values
#'
#' @param data Data of the groups.
#' @param par Parameters of the model fitted to `data`.
#' @param scores Category values of the ordinal items (named list).
#' @param n_draws,n_bins See item_fit().
#' @return List with one element per item and group (items of group 1, group 2, ...) in each of:
#'   `n` (cases with the item observed), `n_bins` (fewest bins over the draws), `rmsd` (root of
#'   the mean squared RMSD), `q1` (mean), and the list `bins`, from which the last three are
#'   computed: the rows of `.item_fit_bins()` of all draws, with the column `draw`.
#' @noRd
#' @keywords internal
.item_fit_statistics <- function(data, par, scores, n_draws, n_bins) {
  out <- Map(function(y, p) {
    draws <- .pv_group_draws(y, p, n_draws = n_draws, burnin = .item_fit_burnin,
                             thin = .item_fit_thin, chain = length(scores) > 0L)
    # One matrix for all draws: the cases of draw 1, of draw 2, ...
    eta <- matrix(aperm(draws, c(1L, 3L, 2L)), ncol = dim(draws)[2L])
    lapply(seq_len(ncol(y)), function(j) {
      sc    <- scores[[colnames(y)[j]]]
      seen  <- which(!is.na(y[, j]))
      n     <- length(seen)
      rows  <- rep((seq_len(n_draws) - 1L) * nrow(y), each = n) + seen
      m     <- .item_fit_moments(p, j, eta[rows, , drop = FALSE], sc)
      resid <- (if (p$ord[j]) sc[y[seen, j]] else y[seen, j]) - m$mean
      bins  <- lapply(seq_len(n_draws), function(d) {
        i <- (d - 1L) * n + seq_len(n)
        cbind(draw = d, .item_fit_bins(resid[i], m$mean[i], m$var[i], n_bins))
      })
      s <- vapply(bins, .item_fit_summary, numeric(3L))
      list(n = n, n_bins = as.integer(min(s["n_bins", ])), rmsd = sqrt(mean(s["msd", ])),
           q1 = mean(s["q1", ]), bins = do.call(rbind, bins))
    })
  }, data, par)
  out <- unlist(unname(out), recursive = FALSE)
  pick <- function(what, type) vapply(out, `[[`, type, what)
  list(n = pick("n", 1L), n_bins = pick("n_bins", 1L), rmsd = pick("rmsd", 1), q1 = pick("q1", 1),
       bins = lapply(out, `[[`, "bins"))
}

#' Bins for the attribute `lavdiag_item_fit_bins`
#'
#' @param observed Result of `.item_fit_statistics()` for the observed data.
#' @param curves List of the matrices `curves` of the replicates, see `.item_fit_replicate()`.
#' @param gid,item Group number and item of the rows of the table of item_fit().
#' @return `list(observed, simulated)`, described in the documentation of item_fit().
#' @noRd
#' @keywords internal
.item_fit_bin_data <- function(observed, curves, gid, item) {
  b    <- do.call(rbind, observed$bins)
  rows <- rep(seq_along(gid), vapply(observed$bins, nrow, 1L))
  list(
    observed = tibble::tibble(
      .gid     = gid[rows],
      item     = item[rows],
      .draw    = as.integer(b[, "draw"]),
      bin      = as.integer(b[, "bin"]),
      n        = as.integer(b[, "n"]),
      expected = b[, "expected"],
      resid    = b[, "resid"],
      se       = sqrt(b[, "var"])
    ),
    # from bins x units x replicates
    simulated = aperm(
      array(unlist(curves), c(dim(curves[[1L]]), length(curves)),
            list(bin = NULL, unit = .item_fit_unit(gid, item), sim = NULL)),
      c(3L, 1L, 2L)
    )
  )
}

# Reference --------------------------------------------------------------------------

#' One replicate of the reference
#'
#' Simulates a dataset, fits the model to it and computes the statistics from this fit. A
#' dataset that cannot be used is replaced by another one. Runs in the workers of item_fit().
#'
#' @param r Number of the replicate (not used; the argument of future_map()).
#' @param job List of `par`, `data`, `spec`, `info`, `scores`, `n_draws`, `n_bins`.
#' @return `list(q1, curves, redrawn)`: Q1 of the items; their mean residuals per bin, averaged
#'   over the draws (matrix, bins in rows, items in columns); and the number of discarded datasets
#'   per reason.
#' @noRd
#' @keywords internal
.item_fit_replicate <- function(r, job) {
  redrawn <- stats::setNames(integer(length(.item_fit_reasons)), .item_fit_reasons)
  message <- NULL
  for (attempt in seq_len(.item_fit_max_attempts)) {
    y   <- .item_fit_simulate(job$par, job$data)
    new <- .item_fit_try(y, job$par, job$spec, job$info)
    if (!is.null(new$par)) {
      s <- .item_fit_statistics(y, new$par, job$scores, job$n_draws, job$n_bins)
      curves <- vapply(s$bins, .item_fit_curve, numeric(job$n_bins), what = "resid",
                       n_bins = job$n_bins)
      return(list(q1 = s$q1, curves = curves, redrawn = redrawn))
    }
    redrawn[new$reason] <- redrawn[new$reason] + 1L
    message <- new$message %||% message
  }
  rlang::abort(paste0(
    "item_fit(): ", .item_fit_max_attempts, " simulated datasets in a row could not be used (",
    .item_fit_count_text(redrawn), ")", if (!is.null(message)) paste0("; last message: ", message),
    ". The model may be too unstable at this sample size for a reference by simulation."
  ))
}

#' Counts of discarded datasets as text, e.g. "3 not converged, 1 improper solution"
#' @noRd
#' @keywords internal
.item_fit_count_text <- function(x) {
  x <- x[x > 0L]
  paste(x, names(x), collapse = ", ")
}

#' p-values from the statistics of the replicates
#'
#' (1 + number of replicates with Q1 at least as large as the observed one) / (n_sim + 1). A
#' replicate whose Q1 is not finite counts as at least as large.
#'
#' @param observed Observed Q1 of the items.
#' @param reference Matrix, replicates in rows, items in columns.
#' @return p-values; `NA` for an observed value that is not a number.
#' @noRd
#' @keywords internal
.item_fit_p_values <- function(observed, reference) {
  larger <- !is.finite(reference) | reference >= rep(observed, each = nrow(reference))
  p <- (1 + colSums(larger)) / (nrow(reference) + 1)
  p[is.na(observed)] <- NA_real_
  unname(p)
}

# Plot -------------------------------------------------------------------------------

#' Stop if there are too few simulated datasets for the band, for a result with Q1
#'
#' Of the n_sim + 1 curves, the simultaneous band must be able to leave out one, as in
#' `.envelope_n_out()`; the pointwise band needs one value beyond each of its two limits.
#'
#' @param n_sim Number of simulated datasets.
#' @param band,level Arguments of item_fit_plot().
#' @return Invisibly `NULL`; aborts if there are too few.
#' @noRd
#' @keywords internal
.item_fit_plot_check_n_sim <- function(n_sim, band, level) {
  alpha  <- 1 - level
  needed <- if (band == "simultaneous") 1 else 2
  # The constant absorbs the rounding error of alpha, as in `.envelope_n_out()`
  if (alpha * (n_sim + 1) + 1e-8 >= needed) return(invisible(NULL))
  rlang::abort(sprintf(
    paste0("%d simulated datasets are too few for a %s band with `level = %s`. Run item_fit() ",
           "with `n_sim` of at least %.0f or lower `level`."),
    n_sim, band, format(level), ceiling(needed / alpha - 1e-8) - 1
  ))
}

#' Points and band of one panel, for a result with Q1
#'
#' Bins without a mean residual in the observed or in some simulated dataset (possible with fewer
#' cases than bins or with equal expected values) have no band; the band is that of the
#' other bins.
#'
#' @param observed Rows of the attribute's `observed` for the item and group.
#' @param simulated Matrix, simulated datasets in rows, bins in columns.
#' @param band,level Arguments of item_fit_plot().
#' @return Tibble with one row per bin that has observed cases: `bin`, `expected`, `resid`, `lower`
#'   and `upper` (`NA` without a band) and `outside`.
#' @noRd
#' @keywords internal
.item_fit_plot_panel_q1 <- function(observed, simulated, band, level) {
  n_bins <- ncol(simulated)
  resid  <- .item_fit_curve(observed, "resid", n_bins)
  lower  <- upper <- rep(NA_real_, n_bins)
  used   <- which(is.finite(resid) & colSums(!is.finite(simulated)) == 0)
  if (length(used)) {
    sim <- simulated[, used, drop = FALSE]
    if (band == "simultaneous") {
      env <- .global_envelope(resid[used], sim, level, "two.sided")
      lower[used] <- env$lower
      upper[used] <- env$upper
    } else {
      # Type 6: the quantile p is the value number p (n + 1) of n ordered values
      limits <- apply(sim, 2L, stats::quantile, probs = (1 + c(-1, 1) * level) / 2, type = 6,
                      names = FALSE)
      lower[used] <- limits[1L, ]
      upper[used] <- limits[2L, ]
    }
  }
  tibble::tibble(
    bin      = seq_len(n_bins),
    expected = .item_fit_curve(observed, "expected", n_bins),
    resid    = resid,
    lower    = lower,
    upper    = upper,
    # The limits of the envelope are values of the curves themselves, the observed one included,
    # so this comparison is exact: a point on the limit is not outside
    outside  = !is.na(lower) & (resid < lower | resid > upper)
  )[!is.na(resid), ]
}
