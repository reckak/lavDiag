# Internal helpers of item_fit(), some of them shared with person_fit() (the argument `fun` names
# the function in the messages): checks of the model, refitting a lavaan model to
# other data, simulating data from a fit, the binned statistics of an item and the
# replicates of the reference.
#
# The method is that of dev/simulations/item-fit-reference/ (dev/decisions.md, entries
# 44 to 46). For item j in a group and one draw of plausible values eta,
#   r_i = y_ij - E(y_j | eta_i),  v_i = Var(y_j | eta_i),
# with the expectation and variance of the fitted model. The cases are ordered by
# E(y_j | eta_i) and divided into bins b of about equal size n_b; with the mean residual
# d_b of a bin and N = sum(n_b)
#   RMSD = sqrt(sum_b (n_b / N) d_b^2),
#   Q1   = sum_b z_b^2,  z_b = d_b / sqrt(sum_{i in b} v_i / n_b^2).
# The parameters, their notation and the sampler are those of plausible_values()
# (plausible_values_helpers.R); a group is described by `.pv_group_params()`.

# Reasons why a simulated dataset cannot be used and is drawn again, and the number of
# datasets that are tried for one replicate
.item_fit_reasons      <- c("missing category", "fit error", "not converged", "improper solution")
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

# Checks of the model and data ----------------------------------------------------

#' Reject models that item_fit() or person_fit() does not support
#'
#' Multilevel and non-converged models are rejected earlier by `.assert_lavaan_fit()`; a
#' model whose refit does not reproduce its estimates is rejected by
#' `.item_fit_check_refit()`.
#'
#' @param fit lavaan object.
#' @param info `model_info(fit)`.
#' @param fun Name of the exported function for the messages.
#' @param refit Will the model be fitted again? If not, fits of sam(), with sampling weights or
#'   with `cluster` pass, because only their estimates are used.
#' @return Invisibly `NULL`; aborts for unsupported models.
#' @noRd
#' @keywords internal
.item_fit_check_model <- function(fit, info, fun = "item_fit", refit = TRUE) {
  simulates <- fun == "item_fit"                              # refits to simulated datasets
  if (inherits(fit, "blavaan")) {
    rlang::abort(paste0(
      fun, "() does not support blavaan models",
      if (simulates) ": the reference refits the model with lavaan to every simulated dataset", "."
    ))
  }
  .pv_check_model(fit, info, .pv_est_list(fit), fun = fun)

  opt <- lavaan::lavInspect(fit, "options")
  if (refit) {
    call <- if (simulates) "item_fit()" else paste0(fun, "(refit = TRUE)")
    # The parameter table of a sam() fit holds its estimates as starting values, and its options
    # switch the estimation off: refitting would return the same estimates for any data
    if (identical(tolower(opt$estimator), "none")) {
      rlang::abort(paste0(call, " does not support models fitted with lavaan::sam(); use cfa() or sem()."))
    }
    if (isTRUE(opt$.sampling.weights) || isTRUE(opt$.sampling.weights.cluster)) {
      rlang::abort(paste0(
        call, " does not support models fitted with sampling weights: ",
        if (simulates) "the simulated datasets of the reference have none."
        else "the model would be fitted again without them."
      ))
    }
    if (isTRUE(opt$.clustered) || length(info$cluster_var)) {
      rlang::abort(paste0(
        call, " does not support models fitted with `cluster`: ",
        if (simulates) "the simulated datasets of the reference have independent cases."
        else "the model would be fitted again without it."
      ))
    }
  }
  if (isTRUE(opt$.rv) || isTRUE(opt$.dv)) {
    rlang::abort(paste0(fun, "() does not support models with random slopes or definition variables."))
  }
  if (!isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))) {
    rlang::abort(paste0(
      "The solution of the model is not admissible (lavInspect(fit, \"post.check\") is FALSE), ",
      "for example because of a negative variance. ", fun, "() needs a proper solution; fix ",
      "the model first."
    ))
  }
  invisible(NULL)
}

#' Data of the fitted model, one matrix per group
#'
#' @param fun Name of the exported function for the messages.
#' @return List of plain matrices with the same columns: ordinal items as lavaan's codes
#'   1..K, `NA` for missing values.
#' @noRd
#' @keywords internal
.item_fit_data <- function(fit, info, fun = "item_fit") {
  dat <- tryCatch(
    lavaan::lavInspect(fit, "data"),
    error = function(e) {
      rlang::abort(paste0(
        fun, "() needs the raw data of the model, and lavInspect(fit, \"data\") failed. ",
        "Models fitted to summary statistics are not supported."
      ), parent = e)
    }
  )
  dat <- unname(lapply(.fs_as_list(dat), .fs_plain_matrix))
  ov  <- info$observed_variables
  if (!all(vapply(dat, function(x) setequal(colnames(x), ov), NA))) {
    rlang::abort(paste0(fun, "() needs the same observed variables in every group."))
  }
  lapply(dat, function(x) x[, ov, drop = FALSE])
}

#' Measurement model and latent moments of every group
#'
#' @param data Data of the groups (`.item_fit_data()`).
#' @param fun Name of the exported function for the messages.
#' @return List of `.pv_group_params()`, one per group; aborts for improper solutions.
#' @noRd
#' @keywords internal
.item_fit_params <- function(fit, info, data, fun = "item_fit") {
  G       <- length(data)
  est     <- .pv_est_list(fit)
  mean_lv <- .fs_as_list(lavaan::lavInspect(fit, "mean.lv"))
  cov_lv  <- .fs_as_list(lavaan::lavInspect(fit, "cov.lv"))
  lapply(seq_len(G), function(g) {
    where <- if (G > 1L) paste0(" in group '", info$group_labels[g], "'") else ""
    .pv_group_params(est[[g]], mean_lv[[g]], cov_lv[[g]], data[[g]], ov_ord = info$ov_ordinal,
                     lv = info$latent_variables, where = where, fun = fun)
  })
}

# Refitting -------------------------------------------------------------------------

#' What is needed to fit the model of `fit` to other data
#'
#' The call of the user is not evaluated again, because its arguments may no longer exist
#' or may have changed. lavaan::lavaan() takes the parameter table and the options of a
#' fitted model instead (`slot_par_table`, `slot_options`): the table holds all parameters,
#' fixed values and constraints, also those that cfa() and `group.equal` added, and the
#' options hold the estimator, the parameterization, the treatment of missing data etc.
#' Changes:
#' * The columns of results are left out of the table. With `est` in the table lavaan would
#'   start from the estimates of `fit`; without it, it computes starting values from the new
#'   data, as it did for the observed data (values given by the user in `ustart` stay).
#' * Models with a rotation: the table of a fit holds the constraints of the rotated solution
#'   in `free`; those of the estimation are in `free.unrotated`.
#' * Automatic bounds of parameters (`bounds`, also used by efa()) are computed from the data, so
#'   those of the observed data are left out. Bounds given by the user are in the same columns; a
#'   model that has both is rejected by `.item_fit_check_refit()`.
#' * Standard errors, tests and the baseline model are switched off. The estimates do not
#'   depend on them. The saturated model (`h1`) is needed by a few estimators only (as in
#'   lavaan's bootstrap).
#'
#' @param info `model_info(fit)`.
#' @return `list(table, options, ordered, groups)`; `groups`: labels, `NULL` for one group.
#' @noRd
#' @keywords internal
.item_fit_refit_spec <- function(fit, info) {
  table <- as.list(lavaan::parTable(fit))
  if (!is.null(table$free.unrotated)) table$free <- table$free.unrotated
  results <- c("start", "est", "se", "est.unrotated", "se.unrotated", "free.unrotated",
               "est.std", "se.std")
  opt <- lavaan::lavInspect(fit, "options")
  if (length(unlist(opt$optim.bounds[c("lower", "upper")]))) results <- c(results, "lower", "upper")
  table <- table[setdiff(names(table), results)]

  opt[c("se", "test")] <- "none"
  opt[c("baseline", "loglik", "store.vcov")] <- FALSE
  opt$h1 <- opt$estimator %in% c("IV", "JS", "JSA", "MGM")

  multi <- info$n_groups > 1L
  opt["group.label"] <- list(if (multi) info$group_labels)
  list(table = table, options = opt, ordered = if (length(info$ov_ordinal)) info$ov_ordinal,
       groups = if (multi) info$group_labels)
}

#' Fit the model to a dataset
#'
#' Warnings and notes of lavaan are not shown: they are about single simulated datasets.
#'
#' @param data List of data matrices, one per group (ordinal items as codes 1..K).
#' @param spec `.item_fit_refit_spec()`.
#' @return The lavaan object; the error of lavaan is not caught.
#' @noRd
#' @keywords internal
.item_fit_refit <- function(data, spec) {
  args <- list(slot_par_table = spec$table, slot_options = spec$options,
               data = as.data.frame(do.call(rbind, data)), ordered = spec$ordered)
  if (!is.null(spec$groups)) {
    args$data[[".lavdiag_group"]] <- rep(spec$groups, times = vapply(data, nrow, 1L))
    args$group <- ".lavdiag_group"
  }
  suppressMessages(suppressWarnings(do.call(lavaan::lavaan, args)))
}

#' Stop unless refitting the observed data reproduces the fit
#'
#' The guard for everything that `.item_fit_refit()` cannot reproduce (for example a weight
#' matrix given by the user): the model-implied moments of both fits are compared. They
#' determine an identified model, and unlike the parameters they do not change when the sign
#' or the rotation of a latent variable does. Covariances and means are compared in units of
#' the model-implied standard deviations; thresholds are standardized already.
#'
#' @param tolerance Largest difference allowed.
#' @param fun Name of the exported function for the messages.
#' @return Invisibly the largest difference; aborts if it exceeds `tolerance`.
#' @noRd
#' @keywords internal
.item_fit_check_refit <- function(fit, data, spec, tolerance = 1e-3, fun = "item_fit") {
  fail <- function(..., parent = NULL) {
    rlang::abort(paste0(
      if (fun == "item_fit") {
        "item_fit() cannot use this model: the reference refits it to simulated data, and "
      } else {
        paste0(fun, "() cannot fit this model again (`refit = TRUE`): ")
      },
      ..., ". Models that lavaan::lavaan() cannot fit again from the parameter table and the ",
      "options of `fit` are not supported."
    ), parent = parent)
  }
  refit <- tryCatch(.item_fit_refit(data, spec), error = function(e) {
    fail("fitting it again to the observed data gave an error (", conditionMessage(e), ")", parent = e)
  })
  if (!isTRUE(lavaan::lavInspect(refit, "converged"))) {
    fail("fitting it again to the observed data did not converge")
  }
  bounds <- function(x) lavaan::parTable(x)[c("lower", "upper")]
  if (is.null(spec$table$lower) && !is.null(lavaan::parTable(fit)$lower) &&
      !isTRUE(all.equal(bounds(fit), bounds(refit), check.attributes = FALSE))) {
    fail("it combines bounds of parameters set in the model syntax with automatic ones (`bounds`)")
  }
  moments <- function(x) {
    m <- lavaan::lavInspect(x, "implied")
    if ("cov" %in% names(m)) list(m) else m
  }
  largest <- max(mapply(function(a, b) {
    s <- sqrt(diag(a$cov))
    max(abs(a$cov - b$cov) / outer(s, s), abs(a$mean - b$mean) / s, abs(a$th - b$th))
  }, moments(fit), moments(refit)))
  if (!isTRUE(largest <= tolerance)) {
    fail("fitting it again to the observed data gave other estimates (largest difference of the ",
         "standardized model-implied moments: ", signif(largest, 2), ")")
  }
  invisible(largest)
}

#' Fit the model to a simulated dataset, if the dataset can be used
#'
#' @param data List of data matrices, one per group.
#' @param par Parameters of the groups from which `data` was simulated (`tau` gives the
#'   numbers of categories). lavaan stops when a category is absent in a group.
#' @param info `model_info()` of the observed fit; names only.
#' @param fun Name of the exported function for the messages.
#' @return `list(par = )`, the parameters of the new fit, or `list(reason = , message = )`
#'   with one of `.item_fit_reasons`.
#' @noRd
#' @keywords internal
.item_fit_try <- function(data, par, spec, info, fun = "item_fit") {
  complete <- all(mapply(function(y, p) {
    all(vapply(names(p$tau)[p$ord], function(j) {
      length(unique(stats::na.omit(y[, j]))) == length(p$tau[[j]]) + 1L
    }, NA))
  }, data, par))
  if (!complete) return(list(reason = "missing category"))
  fit <- tryCatch(.item_fit_refit(data, spec), error = identity)
  if (inherits(fit, "error")) return(list(reason = "fit error", message = conditionMessage(fit)))
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) return(list(reason = "not converged"))
  if (!isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))) {
    return(list(reason = "improper solution"))
  }
  # Stops for solutions at the border, e.g. a correlation of 1, from which no plausible values
  # can be drawn
  new <- tryCatch(.item_fit_params(fit, info, data, fun = fun), error = identity)
  if (inherits(new, "error")) {
    return(list(reason = "improper solution", message = conditionMessage(new)))
  }
  list(par = new)
}

# Simulation -------------------------------------------------------------------------

#' One dataset simulated from the fitted model
#'
#' eta ~ N(alpha, Phi), y* = nu + Lambda eta + eps, eps ~ N(0, Theta); an ordinal item gets
#' the category c with tau_{c-1} < y* <= tau_c. `Theta` of lavInspect(fit, "est") belongs to
#' the scale of tau, nu and Lambda under both parameterizations (ordinal_helpers.R).
#'
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @param data Observed data of the groups: numbers of cases and missing cells.
#' @return List like `data`: ordinal items as codes 1..K, `NA` in the cells that are missing
#'   in `data`.
#' @noRd
#' @keywords internal
.item_fit_simulate <- function(par, data) {
  Map(function(p, x) {
    N   <- nrow(x)
    J   <- ncol(x)
    eta <- matrix(stats::rnorm(N * ncol(p$L)), N) %*% chol(p$Phi) + rep(p$alpha, each = N)
    y   <- tcrossprod(eta, p$L) + rep(p$nu, each = N) +
      matrix(stats::rnorm(N * J), N) %*% chol(p$Theta)
    for (j in which(p$ord)) y[, j] <- findInterval(y[, j], p$tau[[j]], left.open = TRUE) + 1
    y[is.na(x)] <- NA
    dimnames(y) <- list(NULL, colnames(x))
    y
  }, par, data)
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

#' Name of an item in a group, in the third dimension of the simulated curves
#' @noRd
#' @keywords internal
.item_fit_unit <- function(gid, item) paste0(gid, ":", item)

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
