# Internal helpers of item_fit() that do not depend on the test, some of them shared with person_fit() (the
# argument `fun` names the function in the messages): checks of the model, refitting a lavaan model to
# other data, simulating data from a fit, and the table of item_fit(). The tests are in
# item_fit_projection.R ("sum", "max") and item_fit_q1.R (Q1).
#
# The parameters, their notation and the sampler are those of plausible_values()
# (plausible_values_helpers.R); a group is described by `.pv_group_params()`.

# Reasons why a simulated dataset cannot be used
.item_fit_reasons <- c("missing category", "fit error", "not converged", "improper solution")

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

# Table ------------------------------------------------------------------------------

#' Table of item_fit(), without its attributes
#'
#' @param info `model_info()` of the fit.
#' @param n,n_bins,rmsd,statistic,p_value Columns: the items of group 1, of group 2, ...
#' @param test Name of the test.
#' @param p_adjust Method of the correction within a group.
#' @noRd
#' @keywords internal
.item_fit_table <- function(info, n, n_bins, rmsd, test, statistic, p_value, p_adjust) {
  items <- info$observed_variables
  gid   <- rep(seq_len(info$n_groups), each = length(items))
  tibble::tibble(
    .gid       = gid,
    .group     = .item_fit_group_label(gid, info),
    item       = rep(items, info$n_groups),
    n          = n,
    n_bins     = n_bins,
    rmsd       = rmsd,
    test       = test,
    statistic  = statistic,
    p_value    = p_value,
    p_adjusted = .p_adjust_by_group(p_value, gid, p_adjust)
  )
}

#' Labels of groups, `NA` for a model with one group
#' @noRd
#' @keywords internal
.item_fit_group_label <- function(gid, info) {
  if (info$n_groups > 1L) info$group_labels[gid] else rep(NA_character_, length(gid))
}

#' Names of items or latent variables for messages, with the group in multi-group models
#' @noRd
#' @keywords internal
.item_fit_name_in_group <- function(name, gid, info) {
  if (info$n_groups > 1L) paste0(name, " (group ", info$group_labels[gid], ")") else name
}

#' Name of an item in a group, in the attribute `lavdiag_item_fit_bins`
#' @noRd
#' @keywords internal
.item_fit_unit <- function(gid, item) paste0(gid, ":", item)
