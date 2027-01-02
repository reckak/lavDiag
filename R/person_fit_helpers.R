# Internal helpers of person_fit(): p-values from chi-square or from simulated persons, fitting
# the model again without the flagged persons, and the number of workers. The distance itself is
# in person_fit_distance.R.
#
# The method is that of dev/simulations/person-fit/ (dev/decisions.md, entries 70 to 77). The
# references of the function are called `chisq`, `scaled` ("conditional") and `pop` ("marginal")
# there.

# Two distances or standardized distances closer than this are equal. Persons with different
# answers can have the same distance in theory, e.g. if two items have the same parameters.
.person_fit_tolerance <- 1e-9
# Largest share of the variance of the distances that the scores may explain
.person_fit_max_explained <- 0.9
# A continuous indicator with at most this many different values may be an ordinal item
.person_fit_few_values <- 10L

# When `reference = "marginal"` treats persons unequally: share of flagged persons in a group by factor
# scores outside these limits by more than `margin` standard errors. The limits are those of the
# simulation studies (dev/simulations/person-fit/README.md, "Rules for the decisions"); the margin
# avoids warnings by chance if there are few simulated persons.
.person_fit_equal <- list(level = 0.05, lowest = 0.025, highest = 0.075, margin = 2)

# Fitting again: persons with a p-value up to `flag` are left out, until at most the share
# `change` of all persons changes its flag or the model has been fitted again `rounds` times,
# with `n_sim` simulated persons for these intermediate tests
.person_fit_refit <- list(flag = 0.01, change = 0.01, rounds = 10L, n_sim = 20000L)
# Work for one more worker, see `.person_fit_workers()`
.person_fit_worker_cells <- 5e7

# Checks ------------------------------------------------------------------------------

#' Warn if continuous indicators may be ordinal items
#' @param data Data of the groups (`.item_fit_data()`).
#' @param items Names of the continuous indicators.
#' @noRd
#' @keywords internal
.person_fit_check_values <- function(data, items) {
  y <- do.call(rbind, data)[, items, drop = FALSE]
  few <- items[apply(y, 2L, function(x) length(unique(x[!is.na(x)]))) <= .person_fit_few_values]
  if (length(few)) {
    rlang::warn(paste0(
      "person_fit(): the model treats items as continuous that have at most ", .person_fit_few_values,
      " different values: ", paste(few, collapse = ", "), ". If they are ordinal, ",
      if (length(items) == ncol(data[[1L]])) "the chi-square test" else "the comparison with simulated persons",
      " treats persons unequally, depending on their factor scores; fit the model with ",
      "`ordered = TRUE`. See `?person_fit`, section \"Ordinal items analyzed as continuous\"."
    ))
  }
  invisible(NULL)
}

#' Parameters of the groups, with the means that lavaan uses
#'
#' Without a mean structure the intercepts are the means of the items. For a fit with sampling
#' weights these are the weighted means, which `.pv_group_params()` does not know.
#' @inheritParams .item_fit_params
#' @noRd
#' @keywords internal
.person_fit_params <- function(fit, info, data, fun = "person_fit") {
  par <- .item_fit_params(fit, info, data, fun = fun)
  opt <- lavaan::lavInspect(fit, "options")
  if (!isTRUE(opt$.sampling.weights) || !is.null(.pv_est_list(fit)[[1L]]$nu)) return(par)
  weights <- .fs_as_list(lavaan::lavInspect(fit, "sampling.weights"))
  Map(function(p, y, w) {
    p$nu <- unname(colSums(y * as.numeric(w)) / sum(w))       # listwise deletion, no missing values
    p
  }, par, data, unname(weights))
}

# P-values ----------------------------------------------------------------------------

#' Test all persons of all groups with given estimates
#'
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @param data Data of the groups (`.item_fit_data()`).
#' @param reference `"chi-square"`, `"conditional"` or `"marginal"`.
#' @param n_sim Number of simulated persons per group.
#' @param seed Seed of the simulation, the same whenever a call of person_fit() simulates, so that
#'   the rounds of fitting again do not differ by chance.
#' @param labels Labels of the groups, for messages; `NULL` for one group.
#' @return `list(d2, df, p, extreme, warnings, unequal)`: one value per person, the groups one after another; how
#'   extreme the factor scores are, a list with the result of `.person_fit_extreme_p()` for every group; the
#'   warnings of mgcv, and, if the marginal reference treats persons unequally in some group, the
#'   lowest and the highest share of `.person_fit_shares()` over all groups, otherwise `NULL`.
#' @noRd
#' @keywords internal
.person_fit_test <- function(par, data, reference, n_sim = NULL, seed = NULL, labels = NULL) {
  if (reference == "chi-square") {
    mod <- lapply(par, .person_fit_model)
    res <- Map(.person_fit_distance, data, mod)
    d2  <- unlist(lapply(res, `[[`, "d2"))
    df  <- unlist(lapply(res, `[[`, "df"))
    extreme <- Map(function(y, m, d) {
      .person_fit_extreme_p(.person_fit_extreme(y, m), which(!is.na(d$d2)), nrow(y), reference)
    }, data, mod, res)
    return(list(d2 = d2, df = df, p = stats::pchisq(d2, df, lower.tail = FALSE),
                extreme = unname(extreme), warnings = character()))
  }

  # Persons without a degree of freedom are not tested, and nobody gets their missing answers
  use  <- Map(function(p, y) which(.person_fit_answered_df(y, p$L) > 0L), par, data)
  some <- which(lengths(use) > 0L)
  own  <- Map(function(y, i) y[i, , drop = FALSE], data[some], use[some])
  sim  <- withr::with_seed(seed, {
    rows <- lapply(own, function(y) y[sample.int(nrow(y), n_sim, replace = TRUE), , drop = FALSE])
    .item_fit_simulate(par[some], rows)
  })
  # Observed and simulated persons in one matrix: the same answers give the same values
  all  <- Map(rbind, own, sim)
  map  <- .person_fit_map()
  mod  <- lapply(par[some], .person_fit_model)
  dist <- Map(function(m, y) .person_fit_distance(y, m, map = map), mod, all)
  value <- if (reference == "marginal") {
    Map(function(d, o) {
      s <- -seq_len(nrow(o))
      list(z = d$d2, shares = .person_fit_shares(d$d2[s], d$scores[s, , drop = FALSE]))
    }, dist, own)
  } else {
    jobs <- Map(function(p, y, d, o) {
      list(d2 = d$d2, scores = d$scores, df = d$df[1L], n_own = nrow(o),
           gone = is.na(y) %*% (p$L[, colnames(d$scores), drop = FALSE] != 0))
    }, par[some], all, dist, own)
    # one group: nothing to share, and the data would only be copied
    (if (length(jobs) > 1L) map else lapply)(jobs, .person_fit_standardize)
  }

  out <- lapply(seq_along(par), function(g) {
    n <- nrow(data[[g]])
    list(d2 = rep(NA_real_, n), df = rep(nrow(par[[g]]$L) - .person_fit_rank(par[[g]]$L), n),
         p = rep(NA_real_, n),
         extreme = .person_fit_extreme_none(n, colnames(par[[g]]$L)[colSums(par[[g]]$L != 0) > 0]))
  })
  for (k in seq_along(some)) {
    g   <- some[k]
    n   <- nrow(own[[k]])
    if (is.null(value[[k]]$z)) .person_fit_stop_short(value[[k]]$explained, labels[g])
    out[[g]]$d2[use[[g]]] <- dist[[k]]$d2[seq_len(n)]
    out[[g]]$p[use[[g]]]  <- .person_fit_p(value[[k]]$z[seq_len(n)], value[[k]]$z[-seq_len(n)])
    out[[g]]$extreme <- .person_fit_extreme(all[[k]], mod[[k]], dist[[k]]$scores) |>
      .person_fit_extreme_p(use[[g]], nrow(data[[g]]), reference)
  }
  pick   <- function(f) unlist(lapply(out, `[[`, f))
  shares <- do.call(rbind, lapply(value, `[[`, "shares"))
  list(d2 = pick("d2"), df = pick("df"), p = pick("p"), extreme = lapply(out, `[[`, "extreme"),
       warnings = unlist(lapply(value, `[[`, "warnings")),
       unequal = if (any(shares$unequal)) range(shares$share))
}

#' How equally the marginal reference treats persons with different factor scores
#'
#' The simulated persons follow the model. Without a dependence on the scores, 5% of them would have a
#' p-value up to .05 in every group. The groups are those of the simulation studies, but by the scores
#' instead of the true factor values, which an analysis does not know:
#' * the first principal component of the scores, for one factor the score itself, with the borders
#'   -2, -1, 0, 1, 2 (SDs); the two outer groups do not count;
#' * with several factors also the squared distance of the scores from their mean, with its quantiles
#'   .5, .8 and .95 as borders; the group above .95 does not count.
#'
#' @param d2,scores Distances and scores of the simulated persons.
#' @return Data frame with one row per group that has persons: `group`, `n`, `share` (flagged persons)
#'   and `unequal` (see `.person_fit_equal`); `NULL` if all scores are constant.
#' @noRd
#' @keywords internal
.person_fit_shares <- function(d2, scores) {
  limit   <- .person_fit_equal
  flagged <- .person_fit_p(d2, d2) <= limit$level
  scores  <- scores[, apply(scores, 2L, stats::sd) > 1e-8, drop = FALSE]    # a factor without loadings
  if (!ncol(scores)) return(NULL)
  e    <- eigen(stats::cor(scores), symmetric = TRUE)
  keep <- e$values > 1e-8                                     # scores can depend on each other
  pc   <- scale(scores) %*% e$vectors[, keep, drop = FALSE] / rep(sqrt(e$values[keep]), each = length(d2))
  group <- list(score = factor(findInterval(pc[, 1L], -2:2), 1:4))
  if (ncol(pc) > 1L) {
    far <- rowSums(pc^2)
    group$distance <- factor(findInterval(far, stats::quantile(far, c(0.5, 0.8, 0.95))), 0:2)
  }
  out <- do.call(rbind, lapply(names(group), function(what) {
    n <- tabulate(group[[what]], nlevels(group[[what]]))
    data.frame(group = paste0(what, "_", seq_along(n)), n = n,
               share = as.vector(tapply(flagged, group[[what]], mean)))
  }))
  out <- out[out$n > 0L, ]
  outside <- function(border) limit$margin * sqrt(border * (1 - border) / out$n)
  out$unequal <- out$share < limit$lowest - outside(limit$lowest) |
    out$share > limit$highest + outside(limit$highest)
  out
}

#' Degrees of freedom that the answers of every person leave: answered items minus the rank of
#' their loadings
#' @noRd
#' @keywords internal
.person_fit_answered_df <- function(y, L) {
  df <- integer(nrow(y))
  for (i in vctrs::vec_group_loc(unname(!is.na(y)))$loc) {
    o <- !is.na(y[i[1L], ])
    df[i] <- sum(o) - .person_fit_rank(L[o, , drop = FALSE])
  }
  df
}

#' @noRd
#' @keywords internal
.person_fit_rank <- function(L) if (nrow(L)) qr(unname(L))$rank else 0L

#' Share of simulated values that are at least as large
#' @param own,sim Values of the observed and of the simulated persons.
#' @return (1 + number of simulated values at least as large) / (1 + number of simulated values).
#' @noRd
#' @keywords internal
.person_fit_p <- function(own, sim) {
  smaller <- findInterval(own - .person_fit_tolerance, sort(sim), left.open = TRUE)
  (1 + length(sim) - smaller) / (1 + length(sim))
}

#' Standardize distances by their mean and variance among persons with the same scores
#'
#' With nu degrees of freedom, u = ((d2 / nu)^(1/3) - (1 - 2 / (9 nu))) / sqrt(2 / (9 nu)) is close to
#' standard normal if d2 follows chi-square (the transformation of Wilson and Hilferty). Two
#' additive models that are fitted to the simulated persons give the mean and the variance of u as
#' smooth functions of the scores. With missing answers they also contain the number of missing
#' answers among the items of every factor.
#'
#' @param job List with `d2`, `scores` and `gone` (missing answers per factor) of the observed
#'   persons, the first `n_own` ones, and the simulated persons, and `df`.
#' @return `list(z, explained, warnings)`: the standardized values, the share of the variance of u
#'   that the mean model explains, and the warnings of mgcv. If this share is too large, `z` is `NULL`.
#' @noRd
#' @keywords internal
.person_fit_standardize <- function(job) {
  nu     <- 2 / (9 * job$df)
  u      <- ((job$d2 / job$df)^(1 / 3) - (1 - nu)) / sqrt(nu)
  own    <- seq_len(job$n_own)
  terms  <- .person_fit_terms(job$scores, job$gone, own)
  sim    <- terms$data[-own, , drop = FALSE]
  sim$u  <- u[-own]
  warned <- character()
  fit <- function(response, ...) {
    withCallingHandlers(
      mgcv::bam(stats::reformulate(terms$labels, response), data = sim, discrete = TRUE, nthreads = 1L, ...),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }
  mean_fit  <- fit("u")
  sim$sq    <- stats::residuals(mean_fit)^2
  explained <- 1 - sum(sim$sq) / sum((sim$u - mean(sim$u))^2)
  if (!isTRUE(explained <= .person_fit_max_explained)) {
    return(list(z = NULL, explained = explained, warnings = character()))
  }
  sim$sq  <- sim$sq + 1e-8                                    # the gamma distribution has no 0
  var_fit <- fit("sq", family = stats::Gamma("log"))
  # One call for all persons: predict() rounds the scores to a grid that depends on all rows, and
  # persons with the same answers must get the same value
  at <- function(model, ...) as.numeric(stats::predict(model, terms$data, n.threads = 1L, ...))
  list(z = (u - at(mean_fit)) / sqrt(at(var_fit, type = "response")), explained = explained,
       warnings = warned)
}

#' Terms of the two models of `.person_fit_standardize()`
#'
#' @param scores,gone Matrices with a row for every person and a column for every factor.
#' @param own Rows of the observed persons.
#' @return `list(data, labels)`: a data frame with the variables of all persons, and the terms.
#' @noRd
#' @keywords internal
.person_fit_terms <- function(scores, gone, own) {
  colnames(scores) <- paste0("s", seq_len(ncol(scores)))
  colnames(gone)   <- paste0("m", seq_len(ncol(gone)))
  labels <- vapply(colnames(scores), function(s) {
    x <- scores[-own, s]
    # without the differences by rounding, which would count as further values
    n <- length(unique(round(x / stats::sd(x), 6)))
    if (n < 3L) s else sprintf("s(%s, k = %d)", s, min(10L, n))
  }, "")
  # An observed outlier must neither extrapolate nor make the grid of predict() coarser
  for (s in colnames(scores)) {
    limits <- range(scores[-own, s])
    scores[own, s] <- pmin(pmax(scores[own, s], limits[1L]), limits[2L])
  }
  # Constant or linearly dependent counts are left out, e.g. for a bifactor model that of the
  # general factor
  q    <- qr(cbind(1, gone[-own, , drop = FALSE]))
  free <- setdiff(q$pivot[seq_len(q$rank)], 1L) - 1L
  list(data = as.data.frame(cbind(scores, gone[, free, drop = FALSE])),
       labels = c(labels, colnames(gone)[free]))
}

#' Error for scales on which the scores leave nothing to compare
#'
#' This is not only a matter of length: with items of two categories that all have their threshold at
#' the mean of the factor, the score explains the distance completely, also with 24 items.
#' @noRd
#' @keywords internal
.person_fit_stop_short <- function(explained, label = NULL) {
  rlang::abort(paste0(
    "person_fit(): the factor scores determine the distances almost completely",
    if (length(label)) paste0(" in group '", label, "'"),
    if (is.finite(explained)) paste0(" (", format(round(100 * explained, 1)), "% of their variance)"),
    ", so that no persons with similar scores but other distances are left to compare a person with. ",
    "This happens on very short scales, and also on longer ones if the items have two categories and ",
    "are about equally difficult. The test needs a longer scale, or items with more categories or of ",
    "different difficulty. `reference = \"marginal\"` compares with all simulated persons instead, but ",
    "its p-values would mainly depend on the factor scores here."
  ))
}

# Fitting again -----------------------------------------------------------------------

#' Fit the model again without the flagged persons until the flags settle
#'
#' The procedure of Patton et al. (2019, p. 313) with a stricter limit for leaving persons out: all
#' persons are tested with the new estimates, also those who were left out.
#'
#' @param par,data Parameters and data of the groups.
#' @param spec `.item_fit_refit_spec()`.
#' @param info `model_info()`.
#' @param test Function of the parameters with the value of `.person_fit_test()`.
#' @param say Function for messages.
#' @return `list(par, tested, removed, rounds, warnings)`: the last estimates, the test with them, who
#'   was left out of the last fit, the tibble for the attribute, and all warnings of mgcv.
#' @noRd
#' @keywords internal
.person_fit_repeat <- function(par, data, spec, info, test, say) {
  flagged <- function(tested) !is.na(tested$p) & tested$p <= .person_fit_refit$flag
  gid     <- rep(seq_along(data), vapply(data, nrow, 1L))
  tested  <- test(par)
  last    <- list(par = par, tested = tested, removed = logical(length(gid)),
                  rounds = .person_fit_no_rounds(),
                  warnings = tested$warnings)
  stop_early <- function(why) {
    rounds <- nrow(last$rounds)
    rlang::warn(paste0(
      "person_fit(): the model could not be fitted again without ", sum(removed), " flagged persons (",
      why, "). The results are those of ",
      if (rounds) paste0("round ", rounds) else "the original fit", "."
    ))
    last
  }

  removed <- flagged(tested)
  if (!any(removed)) return(last)
  for (round in seq_len(.person_fit_refit$rounds)) {
    kept <- lapply(seq_along(data), function(g) data[[g]][!removed[gid == g], , drop = FALSE])
    fit  <- .item_fit_try(kept, par, spec, info, fun = "person_fit")
    if (is.null(fit$par)) return(stop_early(paste(c(fit$reason, fit$message), collapse = ": ")))
    tested <- tryCatch(test(fit$par), error = identity)
    if (inherits(tested, "error")) return(stop_early(conditionMessage(tested)))
    say("person_fit(): round ", round, ", model fitted again without ", sum(removed), " person",
        if (sum(removed) != 1L) "s")

    now     <- flagged(tested)
    changed <- mean(now != removed)
    last    <- list(par = fit$par, tested = tested, removed = removed,
                    rounds = tibble::add_row(last$rounds, round = round, removed = sum(removed),
                                             changed = changed),
                    warnings = c(last$warnings, tested$warnings))
    if (changed <= .person_fit_refit$change + 1e-12) return(last)
    removed <- now
  }
  rlang::warn(paste0(
    "person_fit(): the flags have not settled after ", round, " rounds of fitting again; in the last ",
    "round they changed for ", format(round(100 * changed, 1)), "% of the persons."
  ))
  last
}

#' The table of the rounds before the first one
#' @noRd
#' @keywords internal
.person_fit_no_rounds <- function() {
  tibble::tibble(round = integer(), removed = integer(), changed = numeric())
}

# Parallel processing -------------------------------------------------------------------

#' `lapply()` under the current plan
#' @noRd
#' @keywords internal
.person_fit_map <- function() {
  if (.is_sequential_plan()) return(lapply)
  function(x, fun, ...) {
    furrr::future_map(x, fun, ..., .options = furrr::furrr_options(seed = NULL, globals = FALSE))
  }
}

#' Number of workers that pay off for `plan = "auto"`
#'
#' The time is about proportional to persons x nodes x items ("cells"), 1e7 per second and process
#' on a desktop computer. A worker has to take over `.person_fit_worker_cells`, i.e. about 5
#' seconds of work, because starting workers and sending them the data takes 1 to 3 seconds. Below
#' about 10 seconds everything therefore runs in this process.
#'
#' @param par,data Parameters and data of the groups.
#' @param n_sim Number of simulated persons per group.
#' @param refit Will the model be fitted again? Three rounds are assumed; in the simulation
#'   study there were one to five on average.
#' @return Integer, at most `.n_local_workers(NULL)`.
#' @noRd
#' @keywords internal
.person_fit_workers <- function(par, data, n_sim, refit) {
  tests <- c(n_sim, if (refit) rep(min(n_sim, .person_fit_refit$n_sim), 3L))
  cells <- mapply(function(p, y) {
    used  <- colSums(p$L != 0) > 0
    K     <- sum(used) + ncol(.person_fit_split_errors(p$Theta)$A)
    # every pattern of answers is computed once
    n_cat <- ifelse(p$ord, lengths(p$tau) + 1 + anyNA(y), Inf)
    sum(pmin(tests + nrow(y), prod(n_cat))) * nrow(.person_fit_nodes(K)$z) * ncol(y)
  }, par, data)
  min(max(1L, as.integer(min(sum(cells) / .person_fit_worker_cells, 1e6))), .n_local_workers(NULL))
}
