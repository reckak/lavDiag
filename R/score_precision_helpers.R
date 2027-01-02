# Internal helpers of score_precision(): which factors can be used, the information of factor and sum scores at given
# values of a factor, and how precise the scores are as a whole. Formulas and their sources:
# dev/research_notes/score_precision.md.
#
# One factor in one group is described by a list `one` (`.score_precision_one()`):
#   lambda, nu   loadings and intercepts of the items of the factor,
#   Theta        their residual covariance matrix; residuals of ordinal items are not correlated,
#   ord, tau     is the item ordinal? thresholds (list, `NULL` for continuous items),
#   values       values of the categories in the sum score (list, `NULL` for continuous items); reversed items have
#                the reversed values,
#   sign, shift  a continuous item y enters the sum score as shift + sign * y,
#   alpha, phi   mean and variance of the factor.

# Simulated persons for the precision of factor scores of ordinal items as a whole, and the seed
.score_precision_persons <- 20000L
.score_precision_seed    <- 1969L
# The numerical integrals over the factor go this many standard deviations to both sides of its mean
.score_precision_width   <- 6

# Factors and items ---------------------------------------------------------------

#' Items of every factor, and why some factors cannot be used
#'
#' @param est `.pv_est_list(fit)`.
#' @param info `model_info(fit)`.
#' @return `list(items, problems)`, both named by the factors that have items: the items whose loading is not zero in
#'   some group, and one string per factor, `NA` if it can be used.
#' @noRd
#' @keywords internal
.score_precision_items <- function(est, info) {
  ov <- info$observed_variables
  lv <- info$latent_variables
  # Not zero in some group
  any_group <- function(what, rows, cols) {
    Reduce(`|`, lapply(est, function(e) unclass(e[[what]])[rows, cols, drop = FALSE] != 0))
  }
  loads   <- any_group("lambda", ov, lv)
  related <- any_group("theta", ov, ov)
  diag(related) <- FALSE
  lv       <- lv[colSums(loads) > 0]
  items    <- stats::setNames(lapply(lv, function(k) ov[loads[, k]]), lv)
  problems <- vapply(items, function(own) {
    cross <- own[rowSums(loads[own, , drop = FALSE]) > 1]
    if (length(cross)) {
      return(paste0("its item(s) ", paste(cross, collapse = ", "), " also load on another factor"))
    }
    pairs <- which(related[own, , drop = FALSE], arr.ind = TRUE)
    a     <- own[pairs[, 1L]]
    b     <- ov[pairs[, 2L]]
    bad   <- a %in% info$ov_ordinal | b %in% info$ov_ordinal | !(b %in% own)
    if (!any(bad)) return(NA_character_)
    pairs <- unique(mapply(function(a, b) paste(ov[ov %in% c(a, b)], collapse = " ~~ "), a[bad], b[bad]))
    paste0("there are residual covariances of ordinal items or with items outside the factor (",
           paste(pairs, collapse = ", "), ")")
  }, "")
  list(items = items, problems = problems)
}

#' Factors to use
#'
#' @param factors Argument of score_precision().
#' @param found Result of `.score_precision_items()`.
#' @param lv Names of all latent variables.
#' @return Names of the factors; aborts if one of them cannot be used.
#' @noRd
#' @keywords internal
.score_precision_factors <- function(factors, found, lv) {
  list_names <- function(x) paste(x, collapse = ", ")
  usable     <- names(found$items)
  if (is.null(factors)) {
    left_out <- setdiff(lv, usable)
    if (!length(usable)) {
      rlang::abort("score_precision() needs a factor with items of its own, and the model has none.")
    }
    if (length(left_out)) {
      message("score_precision(): left out, because no item loads on them directly: ", list_names(left_out), ".")
    }
    factors <- usable
  } else {
    if (!is.character(factors) || !length(factors) || anyNA(factors)) {
      rlang::abort("`factors` must be NULL or a character vector with names of factors.")
    }
    factors <- unique(factors)
    unknown <- setdiff(factors, lv)
    if (length(unknown)) {
      rlang::abort(paste0("`factors` not found in the model: ", list_names(unknown), ". The factors are: ",
                          list_names(lv), "."))
    }
    empty <- setdiff(factors, usable)
    if (length(empty)) {
      rlang::abort(paste0("No item loads directly on these `factors`: ", list_names(empty),
                          ". score_precision() needs factors with items of their own."))
    }
  }
  problems <- found$problems[factors]
  problems <- problems[!is.na(problems)]
  if (length(problems)) {
    clean <- usable[is.na(found$problems)]
    rlang::abort(paste0(
      "score_precision() cannot use ", paste0(names(problems), ": ", problems, collapse = "; "), ".",
      if (length(clean)) paste0(" Use `factors` to select factors without this problem: ", list_names(clean), ".")
    ))
  }
  factors
}

#' Stop if an item has no residual variance
#'
#' lavaan fixes the residual variance of the only item of a factor to 0. Negative variances are
#' rejected by `.item_fit_check_model()`.
#'
#' @param est `.pv_est_list(fit)`.
#' @param items Items of the factors that are used (named list).
#' @param all_items Items of all factors that can be used (named list).
#' @noRd
#' @keywords internal
.score_precision_check_residuals <- function(est, items, all_items) {
  exact <- function(own) {
    own[vapply(own, function(j) any(vapply(est, function(e) e$theta[j, j] <= 0, NA)), NA)]
  }
  bad <- unlist(lapply(items, exact), use.names = FALSE)
  if (!length(bad)) return(invisible(NULL))
  clean <- names(all_items)[lengths(lapply(all_items, exact)) == 0L]
  rlang::abort(paste0(
    "score_precision() cannot use items without residual variance: ", paste(bad, collapse = ", "),
    ". The model takes them as free of error, so the standard error would be 0. lavaan does so if a factor has ",
    "a single item, unless its residual variance is fixed to another value.",
    if (length(clean)) paste0(" Use `factors` to select other factors: ", paste(clean, collapse = ", "), ".")
  ))
}

#' Items that are reversed in the sum score
#'
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @param items Items of the factors that are used (named list).
#' @return Names of the items with a negative loading; none for a factor with negative loadings only. Aborts
#'   if the signs of the loadings differ between the groups.
#' @noRd
#' @keywords internal
.score_precision_reversed <- function(par, items) {
  unlist(lapply(names(items), function(k) {
    # Items in rows, groups in columns. An item can have the loading 0 in some of the groups
    signs  <- matrix(vapply(par, function(p) sign(p$L[items[[k]], k]), numeric(length(items[[k]]))),
                     nrow = length(items[[k]]))
    differ <- apply(signs, 1L, function(s) all(c(-1, 1) %in% s))
    if (any(differ)) {
      rlang::abort(paste0(
        "score_precision(): the sign of the loading on ", k, " differs between the groups for ",
        paste(items[[k]][differ], collapse = ", "), ". The sum score would need to reverse an item in some ",
        "groups only. Use `scores = \"factor\"`, or give the factor the same direction in all groups."
      ))
    }
    negative <- apply(signs, 1L, min) < 0
    if (all(negative)) character() else items[[k]][negative]
  }), use.names = FALSE) %||% character()
}

#' One factor in one group
#'
#' @param p Parameters of the group (`.item_fit_params()`).
#' @param factor Name of the factor.
#' @param own Names of its items.
#' @param values Values of the categories of the ordinal items (named list).
#' @param limits Matrix with the lowest and the highest observed value (rows) of the continuous items (columns).
#' @param reversed Names of the items that are reversed in the sum score.
#' @return The list `one` described at the top of this file.
#' @noRd
#' @keywords internal
.score_precision_one <- function(p, factor, own, values, limits, reversed) {
  at     <- match(own, rownames(p$L))
  ord    <- p$ord[at]
  values <- lapply(stats::setNames(own, own), function(j) {
    v <- values[[j]]
    if (j %in% reversed && !is.null(v)) min(v) + max(v) - v else v
  })
  turned <- own %in% reversed & !ord
  shift  <- numeric(length(own))
  shift[turned] <- colSums(limits[, own[turned], drop = FALSE])
  k <- match(factor, colnames(p$L))
  list(lambda = unname(p$L[at, k]), nu = p$nu[at], Theta = unname(p$Theta[at, at, drop = FALSE]), ord = ord,
       tau = p$tau[at], values = unname(values), sign = ifelse(turned, -1, 1), shift = shift,
       alpha = p$alpha[k], phi = p$Phi[k, k])
}

# Precision at a value of the factor -----------------------------------------------

#' Probabilities of the categories of an ordinal item and their derivatives
#'
#' P_c = Phi(z_c) - Phi(z_{c-1}) with z_c = (tau_c - nu - lambda eta) / sigma. The derivative of Phi(z_c) is
#' -(lambda / sigma) phi(z_c). `.ordinal_predict()` takes the differences on the log scale, so that small
#' probabilities keep their precision in both tails.
#'
#' @param one,j List of the factor and number of the item.
#' @param eta Values of the factor.
#' @return `list(p, dp, dcum)`: matrices with a row per value; `p` and `dp` have a column per category, `dcum` has one
#'   per threshold, the derivative of the probability of a category above it.
#' @noRd
#' @keywords internal
.score_precision_categories <- function(one, j, eta) {
  sigma <- sqrt(one$Theta[j, j])
  slope <- one$lambda[j] / sigma
  tau   <- one$tau[[j]]
  p <- .ordinal_predict(list(tau = tau, nu = one$nu[j], lambda = c(eta = one$lambda[j]), sigma = sigma),
                        cbind(eta = eta), scores = seq_len(length(tau) + 1L))$probs
  dcum <- slope * stats::dnorm(outer(eta, tau, function(eta, tau) (tau - one$nu[j]) / sigma - slope * eta))
  dcum <- matrix(dcum, nrow = length(eta))
  list(p = p, dp = cbind(0, dcum) - cbind(dcum, 0), dcum = dcum)
}

#' Information of the answers and moments of the sum score at values of the factor
#'
#' Information of the answers: ordinal items sum_c P'_c^2 / P_c (Samejima, 1969, eq. 6-8, p. 39), continuous items
#' lambda' Theta^-1 lambda, whose inverse root is the standard error of Bartlett scores. Information of the sum score:
#' the squared slope of its expected value divided by its variance (Lord, 1980, eq. 5-13, p. 73; Nicewander, 2018,
#' eq. 10, p. 353).
#'
#' @param one List of the factor.
#' @param eta Values of the factor.
#' @return List of vectors with a value for each `eta`: `info` (answers), `expected`, `slope` and `var` (of the sum
#'   score) and `info_sum`.
#' @noRd
#' @keywords internal
.score_precision_at <- function(one, eta) {
  con  <- !one$ord
  sign <- one$sign[con]
  info <- rep(.score_precision_continuous(one), length(eta))
  expected <- sum(one$shift[con] + sign * one$nu[con]) + sum(sign * one$lambda[con]) * eta
  slope    <- rep(sum(sign * one$lambda[con]), length(eta))
  var      <- rep(sum(outer(sign, sign) * one$Theta[con, con]), length(eta))
  # a * (a / b) instead of a^2 / b, because a^2 becomes 0 earlier. Nothing is left where b is 0
  ratio <- function(a, b) ifelse(b > 0, a * (a / b), 0)
  for (j in which(one$ord)) {
    cat      <- .score_precision_categories(one, j, eta)
    values   <- one$values[[j]]
    mean     <- drop(cat$p %*% values)
    info     <- info + rowSums(matrix(ratio(cat$dp, cat$p), nrow = length(eta)))
    expected <- expected + mean
    slope    <- slope + drop(cat$dcum %*% diff(values))
    # Sum of squares, never negative by rounding
    var      <- var + rowSums(cat$p * (rep(values, each = length(eta)) - mean)^2)
  }
  list(info = info, expected = expected, slope = slope, var = var, info_sum = ratio(slope, var))
}

#' Information of the continuous items of a factor
#' @param one List of the factor.
#' @return Single number, 0 without continuous items.
#' @noRd
#' @keywords internal
.score_precision_continuous <- function(one) {
  con <- !one$ord
  if (!any(con)) return(0)
  sum(one$lambda[con] * solve(one$Theta[con, con, drop = FALSE], one$lambda[con]))
}

#' Rows of the result for one factor in one group
#'
#' The conditional reliability is that of Nicewander (2018, eqs. 22 and 30) for a factor with the variance phi.
#'
#' @param one List of the factor.
#' @param eta Values of the factor.
#' @param scores Kinds of scores.
#' @param divisor Number by which the sum score is divided: 1, or the number of items.
#' @return Tibble with the columns of score_precision() from `score` on.
#' @noRd
#' @keywords internal
.score_precision_rows <- function(one, eta, scores, divisor = 1) {
  at <- .score_precision_at(one, eta)
  dplyr::bind_rows(lapply(scores, function(score) {
    sum_score <- score == "sum"
    info      <- if (sum_score) at$info_sum else at$info
    tibble::tibble(
      score       = score,
      eta         = eta,
      expected    = if (sum_score) at$expected / divisor else NA_real_,
      sem         = if (sum_score) sqrt(at$var) / divisor else NA_real_,
      information = info,
      se          = 1 / sqrt(info),
      reliability = one$phi * info / (one$phi * info + 1),
      # Far from all thresholds, nothing is left of either information
      efficiency  = ifelse(at$info > 0, info / at$info, NA_real_)
    )
  }))
}

# Precision as a whole ---------------------------------------------------------------

#' Precision of the scores of one factor in one group as a whole
#'
#' @inheritParams .score_precision_rows
#' @return Tibble with a row per score: `score`, `n_items`, `r2_factor`, `reliability`.
#' @noRd
#' @keywords internal
.score_precision_total <- function(one, scores) {
  whole <- vapply(scores, function(score) {
    if (score == "sum") .score_precision_sum_total(one) else c(.score_precision_factor_r2(one), NA)
  }, numeric(2))
  tibble::tibble(score = scores, n_items = length(one$lambda), r2_factor = unname(whole[1L, ]),
                 reliability = unname(whole[2L, ]))
}

#' Values of the factor over its normal distribution
#' @param one List of the factor.
#' @param n Number of values.
#' @return `list(eta, weight)`; the weights have the sum 1.
#' @noRd
#' @keywords internal
.score_precision_grid <- function(one, n = 241L) {
  z <- seq(-.score_precision_width, .score_precision_width, length.out = n)
  w <- stats::dnorm(z)
  list(eta = one$alpha + sqrt(one$phi) * z, weight = w / sum(w))
}

#' Squared correlation of the sum score with the factor, and its reliability
#'
#' With the expected sum score tau(eta) and its conditional variance V(eta), the variance of the sum score is
#' Var(tau) + E(V). Reliability: Var(tau) / (Var(tau) + E(V)) (Wang et al., 2000, eqs. 8 and 10, pp. 146 and 147), the
#' same value as in Green and Yang (2009, eq. 21, p. 160).
#'
#' @param one List of the factor.
#' @return Vector of the two numbers.
#' @noRd
#' @keywords internal
.score_precision_sum_total <- function(one) {
  grid  <- .score_precision_grid(one)
  at    <- .score_precision_at(one, grid$eta)
  mean  <- sum(grid$weight * at$expected)
  true  <- sum(grid$weight * (at$expected - mean)^2)
  total <- true + sum(grid$weight * at$var)
  c(sum(grid$weight * (at$expected - mean) * (grid$eta - one$alpha))^2 / (one$phi * total), true / total)
}

#' Squared correlation of the factor scores with the factor
#'
#' Continuous items: phi I / (phi I + 1), for regression and Bartlett scores. With ordinal items, it is that of the
#' mean of the posterior distribution (EAP score): 1 - E(posterior variance) / phi. The expectation is a mean
#' over persons simulated from the model, whose values of the factor are the quantiles of its distribution. The
#' seed is fixed, so that the result is always the same.
#'
#' @param one List of the factor.
#' @param n Number of simulated persons.
#' @return Single number.
#' @noRd
#' @keywords internal
.score_precision_factor_r2 <- function(one, n = .score_precision_persons) {
  info_con <- .score_precision_continuous(one)
  if (!any(one$ord)) return(one$phi * info_con / (one$phi * info_con + 1))

  eta <- stats::qnorm((seq_len(n) - 0.5) / n, one$alpha, sqrt(one$phi))
  sim <- .score_precision_with_seed(
    list(answer = vapply(which(one$ord), function(j) {
      y <- one$nu[j] + one$lambda[j] * eta + sqrt(one$Theta[j, j]) * stats::rnorm(n)
      findInterval(y, one$tau[[j]], left.open = TRUE) + 1L
    }, integer(n)),
    con = info_con * (eta - one$alpha) + sqrt(info_con) * stats::rnorm(n))
  )
  1 - mean(.score_precision_posterior_var(one, sim$answer, sim$con)) / one$phi
}

#' Evaluate an expression with the fixed seed and fixed kinds of random number generators
#'
#' The random numbers of the session are restored afterwards.
#'
#' @param code Expression.
#' @return Its value.
#' @noRd
#' @keywords internal
.score_precision_with_seed <- function(code) {
  withr::with_seed(.score_precision_seed, code, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
                   .rng_sample_kind = "Rejection")
}

#' Variance of the posterior distribution of the factor, given the answers to its items
#'
#' The posterior distribution is computed on a grid whose steps are shorter than the standard deviation of
#' the narrowest posterior distribution. For a normal distribution and steps of one standard deviation, the error of
#' such a sum is far below the error of the simulation.
#'
#' @param one List of the factor.
#' @param answer Integer matrix with the categories that the persons (rows) chose for the ordinal items (columns).
#' @param con lambda' Theta^-1 (y - nu - lambda alpha) of the persons, which holds all that the continuous items say
#'   about the factor.
#' @return Vector with a value per person.
#' @noRd
#' @keywords internal
.score_precision_posterior_var <- function(one, answer, con) {
  info_con <- .score_precision_continuous(one)
  if (!any(one$ord)) return(rep(one$phi / (one$phi * info_con + 1), length(con)))
  grid  <- .score_precision_fine_grid(one, step = 0.8)
  log_p <- .score_precision_log_p(one, grid$eta)
  prior <- log(grid$weight) - info_con * (grid$eta - one$alpha)^2 / 2
  # At most 4 million numbers in a matrix
  size  <- max(1L, floor(4e6 / length(grid$eta)))
  parts <- split(seq_along(con), ceiling(seq_along(con) / size))
  variance <- lapply(parts, function(i) {
    post <- .score_precision_log_lik(log_p, answer[i, , drop = FALSE]) + outer(con[i], grid$eta - one$alpha) +
      rep(prior, each = length(i))
    post <- exp(post - post[cbind(seq_along(i), max.col(post, ties.method = "first"))])
    post <- post / rowSums(post)
    mean <- drop(post %*% (grid$eta - one$alpha))
    drop(post %*% (grid$eta - one$alpha)^2) - mean^2
  })
  unlist(variance, use.names = FALSE)
}

#' Values of the factor that are close enough for its posterior distributions
#'
#' @param one List of the factor.
#' @param step Largest distance of two values, in standard deviations of the narrowest posterior distribution.
#' @return As from `.score_precision_grid()`.
#' @noRd
#' @keywords internal
.score_precision_fine_grid <- function(one, step) {
  # The information is highest near thresholds, and the peaks of steep items are narrow
  peaks <- unlist(lapply(which(one$ord & one$lambda != 0), function(j) (one$tau[[j]] - one$nu[j]) / one$lambda[j]))
  peaks <- peaks[abs(peaks - one$alpha) < .score_precision_width * sqrt(one$phi)]
  info  <- max(.score_precision_at(one, c(.score_precision_grid(one)$eta, peaks))$info)
  step  <- step / sqrt(one$phi * info + 1)
  .score_precision_grid(one, n = max(61L, ceiling(2 * .score_precision_width / step) + 1L))
}

#' Logarithms of the probabilities of all categories of the ordinal items
#'
#' @param one List of the factor.
#' @param eta Values of the factor.
#' @return List with a matrix per ordinal item: categories in rows, values of the factor in columns. A limit
#'   replaces -Inf, for which the product of matrices in `.score_precision_log_lik()` would not be a number.
#' @noRd
#' @keywords internal
.score_precision_log_p <- function(one, eta) {
  lapply(which(one$ord), function(j) t(pmax(log(.score_precision_categories(one, j, eta)$p), -1e4)))
}

#' Logarithm of the likelihood of the chosen categories
#'
#' @param log_p Result of `.score_precision_log_p()`.
#' @param answer Integer matrix with a row per person and a column per ordinal item.
#' @return Matrix with a row per person and a column per value of the factor.
#' @noRd
#' @keywords internal
.score_precision_log_lik <- function(log_p, answer) {
  first  <- cumsum(c(0L, vapply(log_p, nrow, 1L)))
  chosen <- matrix(0, nrow(answer), first[length(first)])
  for (j in seq_along(log_p)) chosen[cbind(seq_len(nrow(answer)), first[j] + answer[, j])] <- 1
  chosen %*% do.call(rbind, log_p)
}

# Printing ---------------------------------------------------------------------------

#' Lines above the printed table: precision of the scores as a whole
#'
#' @param x Result of score_precision(), rows or columns of it.
#' @param max_rows Largest number of scores that are listed.
#' @return Character vector, empty without the attribute or if `x` has no rows of it.
#' @noRd
#' @keywords internal
.score_precision_note <- function(x, max_rows = 8L) {
  total <- attr(x, "lavdiag_score_precision_total", exact = TRUE)
  if (is.null(total)) return(character())
  by    <- intersect(c(".gid", "factor", "score"), names(x))
  key   <- function(d) do.call(paste, c(unname(as.list(d[by])), sep = "\r"))
  if (length(by)) total <- total[key(total) %in% key(unique(tibble::as_tibble(x)[by])), ]
  if (!nrow(total)) return(character())
  more  <- if (nrow(total) > max_rows) nrow(total) - max_rows + 1L else 0L
  shown <- total[seq_len(nrow(total) - more), ]

  text  <- function(name, values) format(c(name, values))
  right <- function(name, values) format(c(name, ifelse(is.na(values), "-", .fnum(values, 3L))), justify = "right")
  # Objects of older versions do not have the column
  all_items <- "r2_all_items" %in% names(shown) && any(abs(shown$r2_all_items - shown$r2_factor) > 1e-8, na.rm = TRUE)
  lines <- paste0(
    "#   ",
    if (!all(is.na(total$.group))) paste0(text("group", shown$.group), "  "),
    text("factor", shown$factor), "  ", text("score", shown$score), "  ",
    right("r2_factor", shown$r2_factor), "  ",
    if (all_items) paste0(right("r2_all_items", shown$r2_all_items), "  "),
    right("reliability", shown$reliability)
  )
  head <- if (all_items) {
    c("# Scores as a whole (squared correlation with the factor; r2_factor: score from the items of",
      "# the factor, r2_all_items: score from all items of the model, as for regression and EBM scores):")
  } else {
    "# Scores as a whole (r2_factor = squared correlation with the factor):"
  }
  c(head, lines,
    if (more) paste0("#   ... and ", more, " more in attr(x, \"lavdiag_score_precision_total\")"))
}
