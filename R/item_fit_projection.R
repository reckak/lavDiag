# Internal helpers of item_fit(): the tests "sum" and "max", whose p-values need no second fit of
# the model. They are `chi_post` and `max20` of dev/simulations/item-fit-confirm/ (dev/decisions.md,
# entry 105).
#
# Every latent variable of a group is looked at by itself, as a one-factor model of its own items with
# the parameters of the full model. It is standardized: x ~ N(0, 1). Everything that depends on x is
# computed at equally spaced nodes x_q with the weights phi_q of the normal density.
#
#   w_iq   posterior weight of node q for case i, given the observed items of the case
#   s_qb   share of the interval of node q that lies in bin b of 20 bins with equal probability
#   d_ijb  = sum_q w_iq s_qb (y_ij - E(y_j | x_q)), contribution of case i to the residual of item j in bin b
#   S_i    = sum_q w_iq d log p(y_i | x_q) / d parameters, the scores of case i (Louis, 1982; Glas, 1999)
#
# Residuals at estimated parameters vary less than residuals at the true ones. Instead of fitting the model
# again to simulated data, the residuals are replaced by what is left after their projection on the
# scores, which does not depend on the error of the estimates in large samples (Robins, van der Vaart &
# Ventura, 2000, Section 4.1, p. 1150):
#   d*_i = d_i - S_i C,  C = E(S S')^- E(S d'), the expectations from cases simulated from the model.
# The sums over the observed cases, D*_jb, are compared with sums over simulated ones. The scores are those of
# all parameters of the items, whether they are free, fixed or held equal in the model: the tests are
# about the shape of the curve only.

# Number of bins, and the smallest number of simulated cases of a group
.item_fit_proj_bins <- 20L
.item_fit_n_cases   <- 20000L

# Smallest posterior SD of a latent variable for which the tests are computed
.item_fit_min_sd <- 0.02

#' Tests of all items without a second fit of the model
#'
#' @param data Data of the groups (`.item_fit_data()`).
#' @param par Parameters of the groups (`.item_fit_params()`).
#' @param info `model_info()` of the fit.
#' @param scores Category values of the ordinal items (named list).
#' @param test `"sum"` or `"max"`.
#' @param p_adjust,seed Arguments of item_fit().
#' @return The result of item_fit().
#' @noRd
#' @keywords internal
.item_fit_projection <- function(data, par, info, scores, test, p_adjust, seed) {
  run <- function() {
    lapply(seq_along(data), function(g) .item_fit_group(data[[g]], par[[g]], scores, test))
  }
  groups <- if (is.null(seed)) run() else withr::with_seed(seed, run())
  # The items of group 1, of group 2, ... as in the table
  units   <- unlist(lapply(groups, `[[`, "items"), recursive = FALSE)
  pick    <- function(what, type) vapply(units, `[[`, type, what, USE.NAMES = FALSE)
  factors <- do.call(rbind, lapply(groups, `[[`, "factors"))
  factors$.gid <- rep(seq_along(groups), vapply(groups, function(g) nrow(g$factors), 1L))

  .item_fit_warn_no_test(factors, info)
  p_skewed <- stats::pchisq(factors$chisq, 1, lower.tail = FALSE)
  skewness <- tibble::tibble(
    .gid       = factors$.gid,
    .group     = .item_fit_group_label(factors$.gid, info),
    lv         = factors$lv,
    skewness   = factors$skewness,
    chisq      = factors$chisq,
    p_value    = p_skewed,
    p_adjusted = stats::p.adjust(p_skewed, "holm")
  )
  .item_fit_warn_skewed(skewness)

  out <- .item_fit_table(
    info, n = pick("n", 1L), n_bins = pick("n_bins", 1L), rmsd = pick("rmsd", 1), test = test,
    statistic = pick("statistic", 1), p_value = pick("p_value", 1), p_adjust = p_adjust
  )
  unit    <- .item_fit_unit(out$.gid, out$item)
  bins    <- lapply(units, `[[`, "bins")
  rows    <- rep(seq_along(bins), vapply(bins, nrow, 1L))
  largest <- vapply(units, `[[`, numeric(length(units[[1L]]$largest)), "largest")
  colnames(largest) <- unit
  attr(out, "lavdiag_item_fit_meta") <- list(
    test     = test,
    p_adjust = p_adjust,
    seed     = seed,
    n_cases  = vapply(groups, `[[`, 1L, "n_cases"),
    n_ref    = groups[[1L]]$n_ref
  )
  attr(out, "lavdiag_item_fit_bins") <- list(
    observed = tibble::tibble(.gid = out$.gid[rows], item = out$item[rows], do.call(rbind, bins)),
    largest  = largest
  )
  attr(out, "lavdiag_item_fit_skewness") <- skewness
  out
}

#' Tests of the items of one group
#'
#' @param y Data of the group.
#' @param par Parameters of the group.
#' @param scores,test See `.item_fit_projection()`.
#' @return List: `items`, one result of `.item_fit_result()` per column of `y`; `factors`, data frame with
#'   one row per latent variable that has items (`lv`, `skewness`, `chisq`, `sd`, `worst`); `n_cases` and
#'   `n_ref`, numbers of simulated cases and of values of the reference.
#' @noRd
#' @keywords internal
.item_fit_group <- function(y, par, scores, test) {
  # Whole copies of the group, so that the simulated cases have the missing values of the observed ones
  copies <- ceiling(.item_fit_n_cases / nrow(y))
  y_sim  <- .item_fit_simulate(list(par), list(y[rep(seq_len(nrow(y)), copies), , drop = FALSE]))[[1L]]
  # Enough for Holm's correction: the smallest p-value times the number of items is at most 1 / 40
  n_ref  <- max(if (test == "sum") 9999L else 1999L, 40L * ncol(y))

  has_items <- which(colSums(par$L != 0) > 0)
  results <- lapply(has_items, function(f) {
    at    <- which(par$L[, f] != 0)
    model <- .item_fit_one_factor(par, f, at, scores)
    c(list(at = at), .item_fit_factor_tests(model, y[, at, drop = FALSE], y_sim[, at, drop = FALSE], test, n_ref))
  })
  items <- vector("list", ncol(y))
  for (r in results) items[r$at] <- r$items
  factors <- do.call(rbind, lapply(results, `[[`, "factor"))
  list(items = items, factors = cbind(lv = colnames(par$L)[has_items], factors),
       n_cases = nrow(y_sim), n_ref = n_ref)
}

#' Tests of the items of one latent variable
#'
#' @param model `.item_fit_one_factor()`.
#' @param y,y_sim Observed and simulated data of these items.
#' @param test,n_ref Test, and number of values of its reference.
#' @return List: `items`, one result of `.item_fit_result()` per item; `factor`, data frame with one row.
#' @noRd
#' @keywords internal
.item_fit_factor_tests <- function(model, y, y_sim, test, n_ref) {
  N     <- nrow(y)
  w     <- .item_fit_posterior(model, y)
  about <- lapply(seq_along(model$items), function(j) .item_fit_describe(model, j, y[, j], w))
  lv    <- data.frame(skewness = NA_real_, chisq = NA_real_, sd = model$sd, worst = model$worst)
  if (model$sd < .item_fit_min_sd) {
    n_largest <- if (test == "sum") 1999L else n_ref
    return(list(items = lapply(about, .item_fit_no_result, n_largest = n_largest), factor = lv))
  }

  obs   <- .item_fit_contributions(model, y, w)
  sim   <- .item_fit_contributions(model, y_sim, .item_fit_posterior(model, y_sim))
  S_obs <- colSums(obs$scores)
  S_inv <- .item_fit_inverse(crossprod(sim$scores))
  # Projection of contributions, one row per case: of the simulated cases, and the sum over the observed ones
  project <- function(d_sim, d_obs) {
    C <- S_inv %*% crossprod(sim$scores, d_sim)
    d <- d_sim - sim$scores %*% C
    list(sim = d, sum = drop(colSums(d_obs) - S_obs %*% C), var = colSums(d^2) * N / nrow(y_sim))
  }

  # Score for a skewed latent variable with the density phi(x) (1 + skewness / 6 (x^3 - 3 x)), at 0
  h <- project(sim$skew, obs$skew)
  lv$chisq    <- h$sum^2 / h$var
  lv$skewness <- sqrt(6) * h$sum / h$var

  resid <- lapply(seq_along(model$items), function(j) {
    d    <- project(sim$resid[[j]], obs$resid[[j]])
    d$sd <- sqrt(d$var)
    # Variance of the residuals given x, with the expected number of cases in a bin
    d$v  <- about[[j]]$n * drop(crossprod(model$share, model$phi * model$items[[j]]$var))
    # An item with little residual variance has bins in which its answer is certain. Their residuals are
    # 0 or rounding errors
    d$used <- d$sd > 1e-8 * max(d$sd) & d$v > 1e-16 * max(d$v)
    d
  })
  reference <- if (test == "sum") {
    lapply(resid, .item_fit_reference_sum, N = N, n_ref = n_ref)
  } else {
    .item_fit_reference_max(resid, N = N, n_ref = n_ref)
  }
  list(items = Map(.item_fit_result, about, resid, reference, test = test), factor = lv)
}

# Model of one latent variable ---------------------------------------------------------

#' One-factor model of the items of a latent variable, at the nodes
#'
#' With x = (eta - alpha) / sqrt(Phi) the loading of an item is l = lambda sqrt(Phi) and its intercept
#' m = nu + lambda alpha.
#'
#' @param par Parameters of the group.
#' @param f Number of the latent variable.
#' @param at Numbers of its items.
#' @param scores Category values of the ordinal items (named list).
#' @return List: `x`, nodes; `phi`, their weights; `share`, matrix nodes x bins; `items`, a list per item with
#'   `ordinal`, `l`, `m`, `t` (residual variance) and, at the nodes, `mean` and `var` of the item, for an
#'   ordinal one also `tau`, `scores` and `prob` (nodes x categories); `sd`, a lower bound of the posterior SD of
#'   x; `worst`, the name of the item with the largest l^2 / t.
#' @noRd
#' @keywords internal
.item_fit_one_factor <- function(par, f, at, scores) {
  l <- par$L[at, f] * sqrt(par$Phi[f, f])
  m <- par$nu[at] + par$L[at, f] * par$alpha[f]
  t <- diag(par$Theta)[at]
  # For ordinal items l^2 / t is the information of the latent response, more than that of the answer
  information <- l^2 / t
  sd <- 1 / sqrt(1 + sum(information))

  # With a step of at most the posterior SD, sums over the nodes have a relative error of about 3e-9
  half  <- ceiling(6 / min(0.1, max(sd, .item_fit_min_sd)) - 1e-8)
  x     <- 6 * seq(-half, half) / half
  step  <- 6 / half
  # Share of the interval of every node below the limits of the bins: 0 for the first limit, 1 for the last, so
  # that the outer nodes belong wholly to the outer bins
  limits <- stats::qnorm(seq(0, 1, length.out = .item_fit_proj_bins + 1L))
  below  <- vapply(limits, function(b) pmin(pmax((b - x) / step + 0.5, 0), 1), x)

  items <- lapply(seq_along(at), function(i) {
    item <- list(ordinal = par$ord[at[i]], l = l[[i]], m = m[[i]], t = t[[i]])
    if (!item$ordinal) {
      return(c(item, list(mean = item$m + item$l * x, var = rep(item$t, length(x)))))
    }
    sc   <- scores[[rownames(par$L)[at[i]]]]
    tau  <- par$tau[[at[i]]]
    p    <- .ordinal_predict(list(tau = tau, nu = item$m, sigma = sqrt(item$t), lambda = c(x = item$l)),
                             cbind(x = x), scores = sc)
    c(item, list(
      mean = p$mu, var = rowSums(p$probs * outer(-p$mu, sc, `+`)^2), tau = tau, scores = sc,
      # Never 0, because its logarithm and its inverse are needed
      prob = pmax(p$probs, 1e-300)
    ))
  })
  phi <- stats::dnorm(x)
  list(x = x, phi = phi / sum(phi), share = below[, -1L] - below[, -ncol(below)], items = items, sd = sd,
       worst = rownames(par$L)[at[which.max(information)]])
}

#' Posterior weights of the nodes, given the observed items of every case
#'
#' @param model `.item_fit_one_factor()`.
#' @param y Data of its items.
#' @return Matrix cases x nodes; every row has the sum 1. A case without answers gets the prior.
#' @noRd
#' @keywords internal
.item_fit_posterior <- function(model, y) {
  # Logarithms of the weights. The prior and the continuous items together are a x - b x^2 / 2 plus a constant of
  # the case, which cancels below; (y - m - l x)^2 / (2 t) has the terms -l (y - m) / t x and l^2 / (2 t) x^2
  a <- rep(0, nrow(y))
  b <- rep(1, nrow(y))
  for (j in seq_along(model$items)) {
    item <- model$items[[j]]
    if (item$ordinal) next
    seen    <- !is.na(y[, j])
    a[seen] <- a[seen] + item$l * (y[seen, j] - item$m) / item$t
    b[seen] <- b[seen] + item$l^2 / item$t
  }
  log_w <- outer(a, model$x) - outer(b, model$x^2 / 2)
  for (j in seq_along(model$items)) {
    item <- model$items[[j]]
    if (!item$ordinal) next
    # One row per category, and a row of 0 for a missing answer
    log_p <- rbind(t(log(item$prob)), 0)
    log_w <- log_w + log_p[ifelse(is.na(y[, j]), nrow(log_p), y[, j]), ]
  }
  # Relative to the largest value, so that no case has weights of 0 only
  largest <- log_w[cbind(seq_len(nrow(y)), max.col(log_w, "first"))]
  w <- exp(log_w - largest)
  w / rowSums(w)
}

# Contributions of the cases -----------------------------------------------------------

#' Contributions of every case to the residuals and the scores
#'
#' @param model `.item_fit_one_factor()`.
#' @param y Data of its items.
#' @param w `.item_fit_posterior()` of `y`.
#' @return List: `resid`, one matrix cases x bins per item (d_ijb); `scores`, matrix cases x parameters of all
#'   items; `skew`, one-column matrix with the expectation of (x^3 - 3 x) / sqrt(6).
#' @noRd
#' @keywords internal
.item_fit_contributions <- function(model, y, w) {
  in_bin <- w %*% model$share
  resid <- lapply(seq_along(model$items), function(j) {
    item  <- model$items[[j]]
    value <- .item_fit_values(item, y[, j])
    d     <- value * in_bin - w %*% (model$share * item$mean)
    d[is.na(value), ] <- 0
    d
  })
  scores <- lapply(seq_along(model$items), function(j) .item_fit_scores(model$items[[j]], y[, j], w, model$x))
  list(resid = resid, scores = do.call(cbind, scores), skew = w %*% ((model$x^3 - 3 * model$x) / sqrt(6)))
}

#' Answers on the scale of the residuals: ordinal items as the values of their categories
#' @noRd
#' @keywords internal
.item_fit_values <- function(item, y) if (item$ordinal) item$scores[y] else y

#' Scores of the cases for the parameters of one item
#'
#' Posterior expectations of the derivatives of log p(y | x), which are the derivatives of the log-likelihood of
#' the observed data (Louis, 1982; Glas, 1999). The residual variance of an ordinal item is not a parameter,
#' because it only sets the scale of the thresholds and the loading.
#'
#' @param item Element of `.item_fit_one_factor()$items`.
#' @param y Data of the item.
#' @param w `.item_fit_posterior()`.
#' @param x Nodes.
#' @return Matrix with one row per case, 0 where the item is missing. Columns: intercept, loading and residual
#'   variance of a continuous item, thresholds and loading of an ordinal one.
#' @noRd
#' @keywords internal
.item_fit_scores <- function(item, y, w, x) {
  if (!item$ordinal) {
    r  <- y - item$m
    x1 <- drop(w %*% x)                                     # E(x) and E(x^2) given the answers
    x2 <- drop(w %*% x^2)
    square <- r^2 - 2 * r * item$l * x1 + item$l^2 * x2     # E (r - l x)^2
    S <- cbind((r - item$l * x1) / item$t,
               (r * x1 - item$l * x2) / item$t,
               (square / item$t - 1) / (2 * item$t))
    S[is.na(y), ] <- 0
    return(S)
  }
  # P(y = k | x) = F_k - F_{k-1} with F_k = P(y <= k | x) = pnorm((tau_k - m - l x) / sqrt(t)).
  # `slope`: derivatives of F_0, F_1, ..., F_K with respect to their thresholds; that for l is -x times this
  K     <- ncol(item$prob)
  z     <- outer(-item$m - item$l * x, c(-Inf, item$tau, Inf), `+`) / sqrt(item$t)
  slope <- stats::dnorm(z) / sqrt(item$t)
  S     <- matrix(0, length(y), K)
  for (k in seq_len(K)) {
    at_x <- matrix(0, length(x), K)                         # thresholds 1 to K - 1, loading
    if (k < K)  at_x[, k]      <- slope[, k + 1L]
    if (k > 1L) at_x[, k - 1L] <- -slope[, k]
    at_x[, K] <- -x * (slope[, k + 1L] - slope[, k])
    i <- which(y == k)
    S[i, ] <- w[i, , drop = FALSE] %*% (at_x / item$prob[, k])
  }
  S
}

#' Inverse of the cross-product of the scores
#'
#' The scores of a nearly improper solution are almost collinear, and solve() can fail. Directions with an
#' eigenvalue below 1e-8 of the largest one are left out.
#' @noRd
#' @keywords internal
.item_fit_inverse <- function(a) {
  s <- sqrt(diag(a))
  s[s == 0] <- 1
  e <- eigen(a / outer(s, s), symmetric = TRUE)
  keep <- e$values > 1e-8 * e$values[1L]
  root <- e$vectors[, keep, drop = FALSE] / s
  root %*% (t(root) / e$values[keep])
}

# Statistics and references --------------------------------------------------------------

#' Statistic "sum" for every row of a matrix of residuals
#'
#' Sum of the squared residuals in 10 bins, pairs of the 20, divided by their variances given x.
#' @param D Matrix with one column per bin.
#' @param resid Residuals of the item: element of `resid` in `.item_fit_factor_tests()`.
#' @noRd
#' @keywords internal
.item_fit_stat_sum <- function(D, resid) {
  D[, !resid$used] <- 0
  v     <- ifelse(resid$used, resid$v, 0)
  first <- seq(1L, .item_fit_proj_bins - 1L, by = 2L)
  first <- first[v[first] + v[first + 1L] > 0]
  drop((D[, first, drop = FALSE] + D[, first + 1L, drop = FALSE])^2 %*% (1 / (v[first] + v[first + 1L])))
}

#' Statistic "max" for every row of a matrix of residuals: the largest standardized one of 20 bins
#' @inheritParams .item_fit_stat_sum
#' @noRd
#' @keywords internal
.item_fit_stat_max <- function(D, resid) {
  do.call(pmax, lapply(which(resid$used), function(b) abs(D[, b]) / resid$sd[b]))
}

#' Reference of "sum": normal draws with the covariance matrix of the residuals
#'
#' @param resid Residuals of the item.
#' @param N Number of observed cases.
#' @param n_ref Number of draws.
#' @return List: `statistic`, n_ref values of the statistic; `largest`, the first 1999 values of
#'   the statistic "max", for the band of item_fit_plot().
#' @noRd
#' @keywords internal
.item_fit_reference_sum <- function(resid, N, n_ref) {
  # Not centred: the expectation is 0 in the model
  e <- eigen(crossprod(resid$sim) * N / nrow(resid$sim), symmetric = TRUE)
  D <- matrix(stats::rnorm(n_ref * .item_fit_proj_bins), n_ref) %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  list(statistic = .item_fit_stat_sum(D, resid),
       largest   = .item_fit_stat_max(D[seq_len(1999L), ], resid))
}

#' Reference of "max": sums over N cases that are drawn from the simulated ones
#'
#' The sums of ordinal items are skewed in the outer bins. With normal draws the smallest p-values would be too small
#' for Holm's correction (dev/simulations/item-fit-confirm/README.md, "After the run").
#'
#' @param resid List with the residuals of all items of the latent variable. They share the drawn cases.
#' @param N Number of observed cases.
#' @param n_ref Number of sums.
#' @return List with one element per item, as `.item_fit_reference_sum()`.
#' @noRd
#' @keywords internal
.item_fit_reference_max <- function(resid, N, n_ref) {
  n_cases <- nrow(resid[[1L]]$sim)
  # The mean over the simulated cases is not exactly 0, as it is in the model
  z <- lapply(resid, function(r) r$sim - rep(colMeans(r$sim), each = n_cases))
  largest <- matrix(0, n_ref, length(resid))
  # In blocks, so that no vector has more than about 5 million elements
  block <- max(1L, as.integer(5e6 / N))
  for (rows in split(seq_len(n_ref), (seq_len(n_ref) - 1L) %/% block)) {
    at <- sample.int(n_cases, N * length(rows), replace = TRUE)
    for (j in seq_along(resid)) {
      D <- vapply(seq_len(.item_fit_proj_bins), function(b) colSums(matrix(z[[j]][at, b], N)), numeric(length(rows)))
      largest[rows, j] <- .item_fit_stat_max(matrix(D, length(rows)), resid[[j]])
    }
  }
  lapply(seq_along(resid), function(j) list(statistic = largest[, j], largest = largest[, j]))
}

# Results of an item ---------------------------------------------------------------------

#' Number of cases, RMSD and bins of an item in the observed data
#'
#' The RMSD is the usual one of large-scale assessments: root of the mean squared distance between the curve of
#' the posterior means and that of the model, over the distribution of the latent variable. Without projection.
#'
#' @param model `.item_fit_one_factor()`.
#' @param j Number of the item.
#' @param y Its observed data.
#' @param w `.item_fit_posterior()` of the observed data.
#' @return List: `n`, cases with the item; `rmsd`; `bin_n`, the expected number of these cases per bin; `expected`,
#'   the mean expected value per bin.
#' @noRd
#' @keywords internal
.item_fit_describe <- function(model, j, y, w) {
  item  <- model$items[[j]]
  seen  <- !is.na(y)
  w     <- w[seen, , drop = FALSE]
  cases <- colSums(w)
  # sum_i w_iq (y_i - E(y | x_q)) / sum_i w_iq; nodes far from all cases can have weights of exactly 0
  d <- drop(crossprod(w, .item_fit_values(item, y[seen]))) / cases - item$mean
  d[cases == 0] <- 0
  bin_n <- drop(crossprod(model$share, cases))
  list(n = sum(seen), rmsd = sqrt(sum(model$phi * d^2)), bin_n = bin_n,
       expected = drop(crossprod(model$share, cases * item$mean)) / bin_n)
}

#' Result of an item: statistic, p-value and bins
#'
#' @param about `.item_fit_describe()`.
#' @param resid Residuals of the item.
#' @param reference Its element of the reference.
#' @param test `"sum"` or `"max"`.
#' @return List: `n`, `n_bins`, `rmsd`, `statistic`, `p_value`; `bins`, data frame with `bin`, `n`, `expected`,
#'   `resid` and `se` (means of the bins); `largest`, see `.item_fit_reference_sum()`.
#' @noRd
#' @keywords internal
.item_fit_result <- function(about, resid, reference, test) {
  stat      <- if (test == "sum") .item_fit_stat_sum else .item_fit_stat_max
  statistic <- stat(matrix(resid$sum, 1L), resid)
  used      <- which(resid$used)
  n         <- about$bin_n[used]
  list(
    n         = about$n,
    n_bins    = if (test == "sum") length(unique((used + 1L) %/% 2L)) else length(used),
    rmsd      = about$rmsd,
    statistic = statistic,
    p_value   = (1 + sum(reference$statistic >= statistic)) / (1 + length(reference$statistic)),
    bins      = data.frame(bin = used, n = n, expected = about$expected[used], resid = resid$sum[used] / n,
                           se = resid$sd[used] / n),
    largest   = reference$largest
  )
}

#' Result of an item whose latent variable has no test
#' @param about `.item_fit_describe()`.
#' @param n_largest Length of `largest` in the other results.
#' @return As `.item_fit_result()`, with `NA` and without bins.
#' @noRd
#' @keywords internal
.item_fit_no_result <- function(about, n_largest) {
  list(n = about$n, n_bins = NA_integer_, rmsd = about$rmsd, statistic = NA_real_, p_value = NA_real_,
       bins = data.frame(bin = integer(), n = numeric(), expected = numeric(), resid = numeric(), se = numeric()),
       largest = rep(NA_real_, n_largest))
}

# Warnings -------------------------------------------------------------------------------

#' Warn about latent variables without a test
#' @param factors Latent variables of all groups: `.gid`, `lv`, `sd` and `worst`.
#' @param info `model_info()` of the fit.
#' @noRd
#' @keywords internal
.item_fit_warn_no_test <- function(factors, info) {
  bad <- factors[factors$sd < .item_fit_min_sd, ]
  if (!nrow(bad)) return(invisible(NULL))
  rlang::warn(paste0(
    "item_fit(): an item has almost no residual variance, so the items of its latent variable are not tested ",
    "(NA): ", paste0(bad$worst, " of ", .item_fit_name_in_group(bad$lv, bad$.gid, info), collapse = ", "), "."
  ))
}

#' Warn about skewed latent variables
#' @param skewness Attribute `lavdiag_item_fit_skewness` of the result of item_fit().
#' @noRd
#' @keywords internal
.item_fit_warn_skewed <- function(skewness) {
  bad <- skewness[which(skewness$p_adjusted < 0.05), ]
  if (!nrow(bad)) return(invisible(NULL))
  rlang::warn(paste0(
    "item_fit(): the model assumes normal latent variables, but the data suggest a skewed distribution of ",
    paste0(bad$lv, " (", ifelse(is.na(bad$.group), "", paste0("group ", bad$.group, ", ")), "estimated skewness ",
           sprintf("%.2f", bad$skewness), ")", collapse = ", "),
    ". The test then also flags items that follow the model; see \"Skewed latent variables\" in ?item_fit."
  ))
}
