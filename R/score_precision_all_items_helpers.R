# Internal helpers of score_precision(): squared correlation with the factor of factor scores from all items of the
# model (column `r2_all_items`). Regression and EAP scores of correlated factors use the items of the other factors,
# too.
#
# Everything here is in deviations from the means and in standard deviations of the factors. The parameters of one group
# are a list `p` (`.score_precision_all_params()`):
#   L, Phi     loadings, correlations of the factors,
#   nu         expected value of the variables behind the ordinal items for a person at the means of all factors,
#   Theta      residual covariance matrix of the items,
#   ord, tau   is the item ordinal? thresholds (list, `NULL` for continuous items).
#
# With ordinal items, the result is r2_factor plus the mean reduction of the posterior variance that the other items
# bring. Both variances are computed for the same simulated persons, so that most of the error of the simulation
# cancels:
#   1. `.score_precision_all_simulate()` simulates the persons and their answers;
#   2. the continuous items change the normal distribution of the factors before the ordinal items are considered,
#      which is exact (`.score_precision_all_variance()`);
#   3. `.score_precision_approximate()` finds a normal distribution close to the posterior distribution of each person;
#   4. `.score_precision_importance()` corrects it by importance sampling.

# Simulated persons, points of the importance sampling per person, and persons that share a set of points
.score_precision_all_persons <- 5000L
.score_precision_all_points  <- 512L
.score_precision_all_block   <- 250L
# The points come from a distribution with standard deviations larger by this factor, which covers skewed tails
.score_precision_all_wider   <- 1.5

#' Add the column r2_all_items to the precision as a whole
#'
#' @param total Tibble with the columns `.gid`, `factor`, `score` and `r2_factor`.
#' @param est `.pv_est_list(fit)`.
#' @param par Parameters of the groups (`.item_fit_params()`); only the moments of the factors are used.
#' @param info `model_info(fit)`.
#' @return `total` with the column `r2_all_items` after `r2_factor`. A message says why values are missing.
#' @noRd
#' @keywords internal
.score_precision_add_all_items <- function(total, est, par, info) {
  value <- rep(NA_real_, nrow(total))
  why   <- character()
  for (g in unique(total$.gid[total$score == "factor"])) {
    at  <- which(total$.gid == g & total$score == "factor")
    p   <- .score_precision_all_params(est[[g]], par[[g]], info)
    res <- .score_precision_all_items(p, stats::setNames(total$r2_factor[at], total$factor[at]))
    value[at] <- res$r2
    why <- c(why, res$why)
  }
  why <- why[!is.na(why)]
  if (length(why)) {
    why <- tapply(names(why), factor(why, unique(why)), function(k) paste(unique(k), collapse = ", "))
    message("score_precision(): no precision of scores from all items (r2_all_items is NA) for ",
            paste0(why, ", because of ", names(why), collapse = "; "), ".")
  }
  tibble::add_column(total, r2_all_items = value, .after = "r2_factor")
}

#' Parameters of one group with all items
#'
#' The estimates are not checked here, because a problem with an item matters only for the factors that use
#' it (`.score_precision_all_problem()`).
#'
#' @param e Estimates of the group, element of `.pv_est_list(fit)`.
#' @param p Parameters of the group (`.item_fit_params()`).
#' @param info `model_info(fit)`.
#' @return The list `p` described at the top of this file.
#' @noRd
#' @keywords internal
.score_precision_all_params <- function(e, p, info) {
  ov  <- info$observed_variables
  lv  <- colnames(p$Phi)
  ord <- stats::setNames(ov %in% info$ov_ordinal, ov)
  L   <- unclass(e$lambda)[ov, lv, drop = FALSE]
  sd  <- sqrt(diag(p$Phi))
  nu  <- stats::setNames(numeric(length(ov)), ov)
  if (any(ord)) nu[ord] <- unclass(e$nu)[ov[ord], 1L] + drop(L[ord, , drop = FALSE] %*% p$alpha)
  list(
    L = L * rep(sd, each = length(ov)), Phi = p$Phi / outer(sd, sd), nu = nu, ord = ord,
    Theta = unclass(e$theta)[ov, ov, drop = FALSE],
    tau = lapply(stats::setNames(ov, ov), function(j) if (ord[[j]]) .pv_thresholds(unclass(e$tau), j))
  )
}

#' Precision of scores from all items in one group
#'
#' @param p Parameters of the group (`.score_precision_all_params()`).
#' @param r2 Named vector with `r2_factor` of the factors.
#' @return `list(r2, why)`, both named by the factors. `why` has the reason if the value is missing, otherwise `NA`.
#'   Factors that gain nothing from other items keep their value of `r2_factor` exactly.
#' @noRd
#' @keywords internal
.score_precision_all_items <- function(p, r2) {
  why  <- stats::setNames(rep(NA_character_, length(r2)), names(r2))
  todo <- names(r2)
  while (length(todo)) {
    part <- .score_precision_related(p, todo[1L])
    now  <- intersect(todo, part$factors)
    todo <- setdiff(todo, now)
    # Factors that are related to items other than their own
    now  <- now[vapply(now, function(k) any(p$L[part$items, k] == 0), NA)]
    if (!length(now)) next
    sub  <- .score_precision_all_subset(p, part)
    bad  <- .score_precision_all_problem(sub)
    if (!is.na(bad)) {
      r2[now]  <- NA_real_
      why[now] <- bad
    } else if (any(sub$ord)) {
      # More items never make the mean posterior variance larger, apart from the error of the simulation
      gain     <- pmax(.score_precision_all_gain(sub, now), 0)
      r2[now]  <- r2[now] + ifelse(is.finite(gain), gain, NA_real_)
      why[now] <- ifelse(is.finite(gain), NA_character_, "numerical integrals without a finite result")
    } else {
      r2[now] <- diag(.score_precision_all_continuous(sub)$explained)[now]
    }
  }
  list(r2 = r2, why = why)
}

#' Factors and items that are related to a factor, directly or through others
#' @param p Parameters of the group.
#' @param k Name of the factor.
#' @return `list(factors, items)`; all others are independent of them.
#' @noRd
#' @keywords internal
.score_precision_related <- function(p, k) {
  factors <- colnames(p$L) == k
  items   <- logical(nrow(p$L))
  repeat {
    before  <- c(factors, items)
    items   <- items | rowSums(p$L[, factors, drop = FALSE] != 0) > 0 | rowSums(p$Theta[, items, drop = FALSE] != 0) > 0
    # Correlations of independent factors can differ from 0 by rounding
    factors <- factors | colSums(p$L[items, , drop = FALSE] != 0) > 0 |
      rowSums(abs(p$Phi[, factors, drop = FALSE]) > 1e-10) > 0
    if (identical(c(factors, items), before)) break
  }
  list(factors = colnames(p$L)[factors], items = rownames(p$L)[items])
}

#' Parameters of some factors and items
#' @param p Parameters of the group.
#' @param part Result of `.score_precision_related()`.
#' @return As `p`.
#' @noRd
#' @keywords internal
.score_precision_all_subset <- function(p, part) {
  list(L = p$L[part$items, part$factors, drop = FALSE], Phi = p$Phi[part$factors, part$factors, drop = FALSE],
       nu = p$nu[part$items], Theta = p$Theta[part$items, part$items, drop = FALSE], ord = p$ord[part$items],
       tau = p$tau[part$items])
}

#' Why the precision of scores from all items cannot be computed
#' @param p Parameters of the group, only with items that are used.
#' @return Single string, `NA` if there is no problem.
#' @noRd
#' @keywords internal
.score_precision_all_problem <- function(p) {
  items   <- names(p$ord)
  related <- p$Theta != 0 & upper.tri(p$Theta) & outer(p$ord, p$ord, `|`)
  if (any(related)) {
    at <- which(related, arr.ind = TRUE)
    return(paste0("residual covariances of ordinal items (",
                  paste(items[at[, 1L]], items[at[, 2L]], sep = " ~~ ", collapse = ", "), ")"))
  }
  exact <- items[p$ord & diag(p$Theta) <= 0]
  if (length(exact)) return(paste0("ordinal items without residual variance (", paste(exact, collapse = ", "), ")"))
  wrong <- items[p$ord & !vapply(p$tau, function(tau) {
    is.null(tau) || (length(tau) > 0L && !anyNA(tau) && !is.unsorted(tau, strictly = TRUE))
  }, NA)]
  if (length(wrong)) {
    return(paste0("thresholds that are missing or not increasing (", paste(wrong, collapse = ", "), ")"))
  }
  con <- !p$ord
  if (any(con)) {
    values <- eigen(stats::cov2cor(.score_precision_all_implied(p)), symmetric = TRUE, only.values = TRUE)$values
    if (min(values) <= 1e-10) {
      return(paste0("continuous items that determine each other exactly (among ",
                    paste(items[con], collapse = ", "), ")"))
    }
  }
  NA_character_
}

#' Model-implied covariance matrix of the continuous items
#' @param p Parameters of the group.
#' @return Matrix.
#' @noRd
#' @keywords internal
.score_precision_all_implied <- function(p) {
  L <- p$L[!p$ord, , drop = FALSE]
  L %*% p$Phi %*% t(L) + p$Theta[!p$ord, !p$ord, drop = FALSE]
}

#' What the continuous items say about the factors
#'
#' The regression of the factors on the continuous items, whose predicted values are the regression factor scores. With
#' Sigma = Lambda Phi Lambda' + Theta, the weights are W = Phi Lambda' Sigma^-1 and the explained covariance matrix is W
#' Lambda Phi. It needs no inverse of Theta, so items without residual variance are no problem.
#'
#' @param p Parameters of the group.
#' @return `list(weights, explained)`.
#' @noRd
#' @keywords internal
.score_precision_all_continuous <- function(p) {
  L <- p$L[!p$ord, , drop = FALSE]
  if (!nrow(L)) return(list(weights = matrix(0, ncol(L), 0L), explained = 0 * p$Phi))
  weights <- t(solve(.score_precision_all_implied(p), L %*% p$Phi))
  list(weights = weights, explained = weights %*% L %*% p$Phi)
}

# Ordinal and mixed items ----------------------------------------------------------

#' Increase of the squared correlation if the scores use all items instead of the items of the factor
#'
#' @param p Parameters of the group, only with factors and items that are related.
#' @param factors Names of the factors whose precision is needed.
#' @return Vector with a value per factor.
#' @noRd
#' @keywords internal
.score_precision_all_gain <- function(p, factors) {
  .score_precision_with_seed({
    sim <- .score_precision_all_simulate(p, .score_precision_all_persons)
    all <- .score_precision_all_variance(p, sim, factors)
  })
  own <- vapply(factors, function(k) {
    items <- names(p$ord)[p$L[, k] != 0]
    one   <- .score_precision_site(p, items, p$L[items, k], 1)
    con   <- items[!one$ord]
    score <- if (length(con)) {
      drop(sim$y[, con, drop = FALSE] %*% solve(p$Theta[con, con, drop = FALSE], p$L[con, k]))
    } else {
      numeric(nrow(sim$answer))
    }
    .score_precision_posterior_var(one, sim$answer[, items[one$ord], drop = FALSE], score)
  }, numeric(nrow(sim$answer)))
  colMeans(own - all)
}

#' Simulated persons
#' @param p Parameters of the group.
#' @param n Number of persons, even.
#' @return `list(y, answer)`: matrices with the continuous items and with the chosen categories of the ordinal items.
#' @noRd
#' @keywords internal
.score_precision_all_simulate <- function(p, n) {
  con <- names(p$ord)[!p$ord]
  ord <- names(p$ord)[p$ord]
  eta <- .score_precision_points(n, ncol(p$Phi)) %*% chol(p$Phi)
  y   <- matrix(0, n, length(con), dimnames = list(NULL, con))
  if (length(con)) {
    # The residual covariance matrix is singular if an item has no residual variance
    e <- eigen(p$Theta[con, con, drop = FALSE], symmetric = TRUE)
    y[] <- eta %*% t(p$L[con, , drop = FALSE]) +
      matrix(stats::rnorm(n * length(con)), n) %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  }
  answer <- vapply(ord, function(j) {
    ystar <- p$nu[[j]] + drop(eta %*% p$L[j, ]) + sqrt(p$Theta[j, j]) * stats::rnorm(n)
    findInterval(ystar, p$tau[[j]], left.open = TRUE) + 1L
  }, integer(n))
  list(y = y, answer = answer)
}

#' Points that represent a standard normal distribution
#'
#' Multiples of the square roots of prime numbers modulo 1 fill the unit cube evenly. They are shifted at random,
#' transformed to normal quantiles and mirrored, and get exactly the covariance matrix I.
#'
#' @param n Number of points, even.
#' @param r Number of dimensions.
#' @return Matrix with a row per point.
#' @noRd
#' @keywords internal
.score_precision_points <- function(n, r) {
  candidates <- 2:(r^2 + 2)
  primes <- candidates[vapply(candidates, function(i) all(i %% seq_len(floor(sqrt(i)))[-1L] != 0), NA)][seq_len(r)]
  x <- outer(seq_len(n / 2), sqrt(primes)) + rep(stats::runif(r), each = n / 2)
  x <- matrix(stats::qnorm(x %% 1), ncol = r)
  x <- x %*% solve(chol(crossprod(x) / (n / 2)))
  rbind(x, -x)
}

#' Items that depend on the same linear combination of the factors, as the list of one factor
#' @param p Parameters of the group.
#' @param items Names of the items.
#' @param lambda Their loadings on the combination.
#' @param phi Variance of the combination.
#' @return List `one` as in `R/score_precision_helpers.R`.
#' @noRd
#' @keywords internal
.score_precision_site <- function(p, items, lambda, phi) {
  tau <- unname(p$tau[items])
  list(lambda = unname(lambda), nu = unname(p$nu[items]), Theta = unname(p$Theta[items, items, drop = FALSE]),
       ord = unname(p$ord[items]), tau = tau, values = lapply(tau, function(x) seq_len(length(x) + 1L)),
       sign = rep(1, length(items)), shift = numeric(length(items)), alpha = 0, phi = phi)
}

#' Posterior variances of the factors, given the answers to all items
#'
#' @param p Parameters of the group.
#' @param sim Result of `.score_precision_all_simulate()`.
#' @param factors Names of the factors whose variances are needed.
#' @return Matrix with a row per person and a column per factor.
#' @noRd
#' @keywords internal
.score_precision_all_variance <- function(p, sim, factors) {
  n    <- nrow(sim$answer)
  L    <- p$L[p$ord, , drop = FALSE]
  sd   <- sqrt(diag(p$Theta)[p$ord])
  # Given the continuous items, the factors have a normal distribution with these means and this covariance matrix
  con  <- .score_precision_all_continuous(p)
  mean <- sim$y %*% t(con$weights)
  left <- p$Phi - con$explained

  # The factors are mean + M u + a part that the ordinal items say nothing about; the elements of u are independent
  # and standard normal
  e <- eigen((left + t(left)) / 2, symmetric = TRUE)
  e$values[e$values < 1e-10] <- 0
  M <- e$vectors %*% diag(sqrt(e$values), length(e$values))
  s <- svd(L %*% M / sd)
  M <- M %*% s$v[, s$d > 1e-8, drop = FALSE]
  rownames(M) <- rownames(p$Phi)
  rest <- matrix(pmax(diag(left) - rowSums(M^2), 0)[factors], n, length(factors), byrow = TRUE)
  if (!ncol(M)) return(rest)

  center <- rep(p$nu[p$ord], each = n) + mean %*% t(L)
  bounds <- lapply(c(lower = 0L, upper = 1L), function(up) {
    vapply(names(sd), function(j) {
      (c(-Inf, p$tau[[j]], Inf)[sim$answer[, j] + up] - center[, j]) / sd[[j]]
    }, numeric(n))
  })
  normal <- .score_precision_approximate(L %*% M / sd, bounds$lower, bounds$upper)
  rest + .score_precision_importance(p, sim$answer, mean, M, normal, factors)
}

#' Normal distribution close to the posterior distribution of each person
#'
#' The prior distribution is N(0, I). Each answer says that a normal variable with the mean B u and the variance 1 lies
#' between two bounds. One answer after the other is replaced by a normal factor, such that the mean and variance of its
#' linear combination of u are right if all other answers are replaced, too; this is repeated a few times (expectation
#' propagation). The result only has to be close, because `.score_precision_importance()` corrects it.
#'
#' @param B Slopes of the items (rows) on the elements of u (columns).
#' @param lower,upper Bounds, matrices with a row per person and a column per item.
#' @param rounds Largest number of passes over the items.
#' @return `list(mean, cov)`: a matrix (persons, dimensions) and an array (persons, dimensions, dimensions).
#' @noRd
#' @keywords internal
.score_precision_approximate <- function(B, lower, upper, rounds = 10L) {
  n    <- nrow(lower)
  r    <- ncol(B)
  mean <- matrix(0, n, r)
  cov  <- array(rep(diag(r), each = n), c(n, r, r))
  # Precision of the normal factor of each answer, and the precision times its mean
  precision <- shift <- matrix(0, n, nrow(B))
  for (round in seq_len(rounds)) {
    before <- precision
    for (j in seq_len(nrow(B))) {
      cb <- matrix(matrix(cov, n * r) %*% B[j, ], n)
      v  <- drop(cb %*% B[j, ])
      m  <- drop(mean %*% B[j, ])
      # Without this answer
      v0 <- v / (1 - v * precision[, j])
      m0 <- (m - v * shift[, j]) / (1 - v * precision[, j])
      # First two derivatives of the log probability of the answer, in the tail where the probability is small
      s    <- sqrt(1 + v0)
      a    <- (lower[, j] - m0) / s
      b    <- (upper[, j] - m0) / s
      turn <- a + b > 0
      lo   <- ifelse(turn, -b, a)
      hi   <- ifelse(turn, -a, b)
      log_hi <- stats::pnorm(hi, log.p = TRUE)
      log_p  <- log_hi + log(-expm1(stats::pnorm(lo, log.p = TRUE) - log_hi))
      d_lo <- exp(stats::dnorm(lo, log = TRUE) - log_p)
      d_hi <- exp(stats::dnorm(hi, log = TRUE) - log_p)
      d1   <- d_lo - d_hi
      d2   <- d1^2 + ifelse(is.finite(hi), hi * d_hi, 0) - ifelse(is.finite(lo), lo * d_lo, 0)
      d1   <- ifelse(turn, -d1, d1) / s
      d2   <- pmin(pmax(d2, 0), 1) / s^2
      new_precision <- d2 / (1 - v0 * d2)
      new_shift     <- (d1 + m0 * d2) / (1 - v0 * d2)
      more <- new_precision - precision[, j]
      move <- new_shift - shift[, j]
      k    <- more / (1 + more * v)
      mean <- mean + cb * (move - k * (m + v * move))
      cov  <- cov - as.vector(k * cb[, rep(seq_len(r), r)] * cb[, rep(seq_len(r), each = r)])
      precision[, j] <- new_precision
      shift[, j]     <- new_shift
    }
    if (max(abs(precision - before) / (1 + before)) < 0.001) break
  }
  list(mean = mean, cov = cov)
}

#' Posterior variances by importance sampling
#'
#' The points are drawn from a normal distribution that is somewhat wider than the approximation and weighted by the
#' ratio of the posterior density to the density of this distribution. The same points are applied to the approximation
#' itself, whose variances are known, and the error found there is subtracted. Items that depend on the same combination of
#' the factors, such as all items of one factor, have a common table of their log likelihood, which is read by linear
#' interpolation. Each block of persons has its own points, so that their error differs between blocks.
#'
#' @param p Parameters of the group.
#' @param answer Chosen categories of the ordinal items.
#' @param center Means of the factors given the continuous items, one row per person.
#' @param M Factors (rows) as linear combinations of u.
#' @param normal Result of `.score_precision_approximate()`.
#' @param factors Names of the factors whose variances are needed.
#' @return Matrix with the variance of M u: a row per person and a column per factor.
#' @noRd
#' @keywords internal
.score_precision_importance <- function(p, answer, center, M, normal, factors) {
  n <- nrow(answer)
  r <- ncol(M)
  # Combinations of the factors: unit vectors, the same for items with proportional loadings
  L      <- p$L[p$ord, , drop = FALSE]
  L      <- L[rowSums(L != 0) > 0, , drop = FALSE]
  first  <- L[cbind(seq_len(nrow(L)), max.col(L != 0, ties.method = "first"))]
  size   <- sign(first) * sqrt(rowSums(L^2))
  unit   <- L / size
  key    <- apply(round(unit, 8L), 1L, paste, collapse = " ")
  sites  <- lapply(split(rownames(L), factor(key, unique(key))), function(items) {
    along <- unit[items[1L], ]
    one   <- .score_precision_site(p, items, size[match(items, rownames(L))], sum(along * (p$Phi %*% along)))
    eta   <- .score_precision_fine_grid(one, step = 0.2)$eta
    list(items = items, along = along, eta = eta, log_p = .score_precision_log_p(one, eta))
  })
  root <- .score_precision_root(normal$cov) * .score_precision_all_wider

  out <- matrix(0, n, length(factors))
  for (i in split(seq_len(n), ceiling(seq_len(n) / .score_precision_all_block))) {
    x     <- .score_precision_points(.score_precision_all_points, r)
    mean  <- normal$mean[i, , drop = FALSE]
    # Deviations of the linear combination b' u from its mean, a row per person and a column per point
    along <- function(b) tcrossprod(matrix(matrix(root[i, , , drop = FALSE], length(i) * r) %*% b, length(i)), x)
    log_w <- matrix(rowSums(x^2) / 2, length(i), nrow(x), byrow = TRUE)
    for (a in seq_len(r)) log_w <- log_w - (mean[, a] + along(as.numeric(seq_len(r) == a)))^2 / 2
    for (site in sites) {
      b     <- drop(site$along %*% M)
      table <- .score_precision_log_lik(site$log_p, answer[i, site$items, drop = FALSE])
      eta   <- drop(center[i, , drop = FALSE] %*% site$along) + drop(mean %*% b) + along(b)
      steps <- length(site$eta) - 1
      at    <- pmin(pmax((eta - site$eta[1L]) / (site$eta[2L] - site$eta[1L]), 0), steps - 1e-6)
      cell  <- floor(at)
      index <- seq_along(i) + length(i) * cell
      below <- table[index]
      log_w <- log_w + below + (at - cell) * (table[index + length(i)] - below)
    }
    w <- exp(log_w - log_w[cbind(seq_along(i), max.col(log_w, ties.method = "first"))])
    w <- w / rowSums(w)
    # Weights for the normal approximation itself, whose variances are known
    w_normal <- exp(rowSums(x^2) * (1 - .score_precision_all_wider^2) / 2)
    w_normal <- w_normal / sum(w_normal)
    out[i, ] <- vapply(factors, function(k) {
      d     <- along(M[k, ])
      exact <- vapply(i, function(person) sum(M[k, ] * (matrix(normal$cov[person, , ], r) %*% M[k, ])), 0)
      rowSums(w * d^2) - rowSums(w * d)^2 - drop(d^2 %*% w_normal) + exact
    }, numeric(length(i)))
  }
  out
}

#' Cholesky factors of many covariance matrices at once
#' @param cov Array (persons, dimensions, dimensions).
#' @return Array of the same size: `[i, , ]` is the upper triangular matrix R of person i with R'R = cov.
#' @noRd
#' @keywords internal
.score_precision_root <- function(cov) {
  r    <- dim(cov)[2L]
  root <- array(0, dim(cov))
  for (a in seq_len(r)) {
    for (b in a:r) {
      rest <- cov[, a, b]
      for (k in seq_len(a - 1L)) rest <- rest - root[, k, a] * root[, k, b]
      root[, a, b] <- if (a == b) sqrt(rest) else rest / root[, a, a]
    }
  }
  root
}
