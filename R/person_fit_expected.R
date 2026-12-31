# Internal helpers of person_fit_plot(): the distribution of every answer of a person under the model,
# given the other answers of the person, p(y_j | y_-j). Notation as in person_fit_distance.R.
#
# The answer itself is left out, so that it does not pull the expected answer toward itself. Missing
# answers are not used. The factors have the distribution of the person's group, N(alpha, Phi).
#
# * Continuous indicators only: y ~ N(mu, Sigma) with Sigma = Lambda Phi Lambda' + Theta, so the
#   distribution is a conditional normal distribution (`.person_fit_expected_normal()`).
# * Ordinal and mixed indicators: given z = (eta - alpha, xi), the items are independent, also if errors
#   are correlated, and p(y_j | y_-j) = E(p(y_j | z) | y_-j). The nodes and weights for the mean over z
#   are those of the distance, with y_j as a missing answer (`.person_fit_expected_nodes()`).

# Number of nodes for the two types of the plot, and their SD relative to the normal approximation at the
# mode. The distance has 32 or a few more nodes with the SD 1.05, because it needs far more evaluations.
# One dimension always has 201 evenly spaced nodes, which are practically exact.
# Compared with 65,536 nodes for eight models of dev/simulations/person-fit-function/distance_checks.R (one to four
# factors, correlated errors, loadings up to .98; 12 persons, half with random answers), the RMS error of the
# probabilities was at most .0009 and the largest one .004 (detail), and .003 and .012 (overview, where the largest
# error of an expected answer was .02 categories).
.person_fit_expected_n     <- c(detail = 4096L, overview = 1024L)
.person_fit_expected_widen <- 1.5

#' Distribution of every answer given the other answers
#'
#' @param y Data matrix of some persons of one group, as in `.person_fit_distance()`.
#' @param par Parameters of the group (`.pv_group_params()`).
#' @param items Numbers of the items whose distributions are wanted. All answers are used in any case.
#' @param R Number of nodes with ordinal items and more than one dimension.
#' @return List of distributions, persons within items: `list(p)`, the probabilities of the categories
#'   of an ordinal item, or `list(w, m, s)`, a mixture of normal distributions with the weights `w`,
#'   the means `m` and the SD `s`.
#' @noRd
#' @keywords internal
.person_fit_expected <- function(y, par, items = seq_len(ncol(y)), R = .person_fit_expected_n[["detail"]]) {
  y <- unname(as.matrix(y))
  if (any(par$ord)) .person_fit_expected_nodes(y, par, items, R) else .person_fit_expected_normal(y, par, items)
}

#' Mean and SD of a distribution
#' @param d Distribution of `.person_fit_expected()`.
#' @param values Numbers that stand for the categories of an ordinal item.
#' @return Vector of two numbers.
#' @noRd
#' @keywords internal
.person_fit_moments <- function(d, values = seq_along(d$p)) {
  if (!is.null(d$p)) d <- list(w = d$p / sum(d$p), m = values, s = 0)
  m <- sum(d$w * d$m)
  c(m, sqrt(sum(d$w * (d$m - m)^2) + d$s^2))
}

#' Continuous indicators only: conditional normal distributions
#'
#' With Q the inverse of Sigma for the answered items and e = y - mu, an answered item has the mean
#' y_j - (Q e)_j / Q_jj and the variance 1 / Q_jj given the other ones; an item without an answer has
#' the mean mu_j + Sigma_jo Q e and the variance Sigma_jj - Sigma_jo Q Sigma_oj.
#' @inheritParams .person_fit_expected
#' @noRd
#' @keywords internal
.person_fit_expected_normal <- function(y, par, items) {
  mu    <- par$nu + drop(par$L %*% par$alpha)
  Sigma <- unname(par$L %*% par$Phi %*% t(par$L) + par$Theta)
  m <- v <- matrix(0, nrow(y), ncol(y))
  for (i in seq_len(nrow(y))) {
    o  <- !is.na(y[i, ])
    Q  <- if (any(o)) chol2inv(chol(Sigma[o, o])) else matrix(0, 0L, 0L)
    Qe <- drop(Q %*% (y[i, o] - mu[o]))
    S  <- Sigma[!o, o, drop = FALSE]
    m[i, o]  <- y[i, o] - Qe / diag(Q)
    v[i, o]  <- 1 / diag(Q)
    m[i, !o] <- mu[!o] + drop(S %*% Qe)
    v[i, !o] <- diag(Sigma)[!o] - rowSums((S %*% Q) * S)
  }
  Map(function(m, v) list(w = 1, m = m, s = sqrt(v)), m[, items], v[, items])
}

#' Ordinal and mixed indicators: means over the nodes of the distance
#' @inheritParams .person_fit_expected
#' @noRd
#' @keywords internal
.person_fit_expected_nodes <- function(y, par, items, R) {
  mod <- .person_fit_model(par)
  if (ncol(mod$W) == 1L) R <- 201L
  mod$nodes <- .person_fit_nodes(ncol(mod$W), R)
  mod$nodes$z <- mod$nodes$z * .person_fit_expected_widen / .person_fit_widen
  y    <- .person_fit_answers(y, mod)
  # One row for every person and item, in which this item has no answer
  item <- rep(items, each = nrow(y))
  none <- vapply(mod$items, function(it) if (is.null(it$n)) NA_real_ else length(it$lower), 0)
  y    <- y[rep(seq_len(nrow(y)), length(items)), , drop = FALSE]
  y[cbind(seq_along(item), item)] <- none[item]

  size <- max(1L, as.integer(.person_fit_cells / (R * ncol(y))))
  rows <- split(seq_along(item), (seq_along(item) - 1L) %/% size)
  out  <- lapply(rows, function(i) {
    points <- .person_fit_points(y[i, , drop = FALSE], mod)
    t      <- tcrossprod(points$x, mod$W)
    log_w  <- points$log_w
    for (j in seq_along(mod$items)) {
      log_w <- log_w + .person_fit_answer(t[, j], rep(y[i, j], each = R), mod$items[[j]])$l
    }
    w <- matrix(.person_fit_weights(log_w, R), R)
    lapply(seq_along(i), function(k) {
      j  <- item[i[k]]
      it <- mod$items[[j]]
      t  <- t[(k - 1L) * R + seq_len(R), j]
      if (is.null(it$n)) return(list(w = w[, k], m = mod$center[j] + t, s = sqrt(it$D)))
      # Not from the table of the item, whose entries are rounded
      list(p = vapply(seq_len(length(it$lower) - 1L), function(c) {
        sum(w[, k] * exp(.person_fit_category(t, it$lower[c], it$upper[c], it$D)$l))
      }, 0))
    })
  })
  unlist(unname(out), recursive = FALSE)
}

#' Range of the answers that the model expects
#'
#' Continuous items: the quantiles (1 - level) / 2 and (1 + level) / 2. Ordinal items:
#' * `"narrowest"`: the narrowest run of neighboring categories with a probability of at least `level`, among
#'   several of the same width the most probable one, then the lower one. Neighboring, so that a rarely used
#'   middle category between two probable ones is not outside.
#' * `"central"`: from the first category with a cumulative probability above (1 - level) / 2 to the first
#'   one with at least (1 + level) / 2. A category is outside if it and all more extreme ones in the same
#'   direction have a probability of at most (1 - level) / 2 together.
#'
#' How many answers are outside: dev/simulations/person-fit-function/plot_range.log.
#' @param d Distribution of `.person_fit_expected()`.
#' @param level Single number between 0 and 1.
#' @param rule `"narrowest"` or `"central"`.
#' @return Lower and upper limit; for ordinal items numbers of categories.
#' @noRd
#' @keywords internal
.person_fit_range <- function(d, level, rule = "narrowest") {
  tail <- (1 - level) / 2
  if (!is.null(d$p)) {
    # The constants absorb rounding errors
    n     <- length(d$p)
    below <- c(0, cumsum(d$p) / sum(d$p))
    if (rule == "central") {
      return(c(which(below[-1L] > tail + 1e-12)[1L], which(below[-1L] >= 1 - tail - 1e-12)[1L]))
    }
    for (width in seq_len(n)) {
      first <- seq_len(n - width + 1L)
      p     <- below[first + width] - below[first]
      if (max(p) >= level - 1e-12) return(which(p >= max(p) - 1e-12)[1L] + c(0, width - 1))
    }
  }
  if (length(d$m) == 1L) return(d$m + c(-1, 1) * d$s * stats::qnorm(1 - tail))
  span <- range(d$m) + c(-1, 1) * d$s * stats::qnorm(1 - tail / 2)
  vapply(c(tail, 1 - tail), function(q) {
    stats::uniroot(function(x) sum(d$w * stats::pnorm(x, d$m, d$s)) - q, span, tol = 1e-8 * d$s)$root
  }, 0)
}
