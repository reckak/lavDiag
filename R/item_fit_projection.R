# Internal helpers of item_fit(): the tests "sum" and "max", whose p-values need no second fit of
# the model. They are `chi_post` and `max20` of dev/simulations/item-fit-confirm/ (dev/decisions.md,
# entries 105 and 107).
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
# The sums over the observed cases, D*_jb, are compared with a reference: sums over cases that are drawn from the simulated
# ones, or, for "sum" in large groups, normal draws with the same covariance matrix. Bins in which the model expects
# hardly any other answer than the most probable one are joined with their neighbours first. The scores are those of
# all parameters of the items, whether they are free, fixed or held equal in the model: the tests are
# about the shape of the curve only.

# Number of bins before any are joined, and the smallest number of simulated cases of a group
.item_fit_proj_bins <- 20L
.item_fit_n_cases   <- 20000L

# Largest group in which "sum" gets its reference from sums of drawn cases, as "max" always does. In small groups the sums of
# ordinal items are so skewed that p-values below .005, which Holm's correction needs, are slightly too small with normal draws: in
# scales with many or steep items of two categories and 200 or 300 cases, at least one item that follows the model was flagged in .060 to
# .078 of the datasets, with sums of drawn cases in .028 to .048. In larger groups normal draws are good enough, faster, and give
# finer p-values (part d of dev/simulations/item-fit-function/)
.item_fit_max_drawn <- 500L

# Smallest posterior SD of a latent variable for which the tests are computed
.item_fit_min_sd <- 0.02

# Smallest expected number of answers other than the most probable one in a bin of an ordinal item, among the observed
# and among the simulated cases. The simulated SD of a bin with fewer is far too small if no such answer occurs.
# dev/simulations/item-fit-function/ sets both to 0 to show what happens without joined bins
.item_fit_min_observed  <- 1
.item_fit_min_simulated <- 20
# Smallest number of bins. Two say nothing about the shape of the curve that the slope and the threshold do not take up
.item_fit_min_bins <- 3L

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

  .item_fit_warn_no_variance(factors, info)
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
  # With a test of its latent variable, an item without a statistic has too few bins
  few_bins <- is.na(out$statistic) & !is.na(out$n_bins)
  .item_fit_warn_few_bins(out$item[few_bins], out$.gid[few_bins], info)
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
    n_ref    = vapply(groups, `[[`, 1L, "n_ref")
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
  # Number of values of the reference. Enough for Holm's correction: the smallest p-value times the number of items is at
  # most 1 / 40. The band of the plot has as many as the sums of drawn cases in every group, so that they fit into one matrix
  drawn     <- test == "max" || nrow(y) <= .item_fit_max_drawn
  n_largest <- max(1999L, 40L * ncol(y))
  n_ref     <- if (drawn) n_largest else max(9999L, n_largest)

  has_items <- which(colSums(par$L != 0) > 0)
  results <- lapply(has_items, function(f) {
    at    <- which(par$L[, f] != 0)
    model <- .item_fit_one_factor(par, f, at, scores)
    c(list(at = at), .item_fit_factor_tests(model, y[, at, drop = FALSE], y_sim[, at, drop = FALSE], test, drawn,
                                            n_ref, n_largest))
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
#' @param test `"sum"` or `"max"`.
#' @param drawn Does the reference consist of sums of drawn cases? Otherwise of normal draws.
#' @param n_ref,n_largest Numbers of values of the reference, and of those for the band of the plot.
#' @return List: `items`, one result of `.item_fit_result()` per item; `factor`, data frame with one row.
#' @noRd
#' @keywords internal
.item_fit_factor_tests <- function(model, y, y_sim, test, drawn, n_ref, n_largest) {
  N      <- nrow(y)
  copies <- nrow(y_sim) / N
  w      <- .item_fit_posterior(model, y)
  about  <- lapply(seq_along(model$items), function(j) .item_fit_describe(model, j, y[, j], w))
  lv     <- data.frame(skewness = NA_real_, chisq = NA_real_, sd = model$sd, worst = model$worst)
  if (model$sd < .item_fit_min_sd) {
    return(list(items = lapply(about, .item_fit_no_result, n_bins = NA_integer_, n_largest = n_largest), factor = lv))
  }

  obs   <- .item_fit_contributions(model, y, w)
  sim   <- .item_fit_contributions(model, y_sim, .item_fit_posterior(model, y_sim))
  S_obs <- colSums(obs$scores)
  S_inv <- .item_fit_inverse(crossprod(sim$scores))
  # Projection of contributions, one row per case: of the simulated cases, and the sum over the observed ones
  project <- function(d_sim, d_obs) {
    C <- S_inv %*% crossprod(sim$scores, d_sim)
    list(sim = d_sim - sim$scores %*% C, sum = drop(colSums(d_obs) - S_obs %*% C))
  }

  # Score for a skewed latent variable with the density phi(x) (1 + skewness / 6 (x^3 - 3 x)), at 0
  h <- project(sim$skew, obs$skew)
  v <- sum(h$sim^2) / copies
  lv$chisq    <- h$sum^2 / v
  lv$skewness <- sqrt(6) * h$sum / v

  resid <- lapply(seq_along(model$items), function(j) {
    .item_fit_residuals(project(sim$resid[[j]], obs$resid[[j]]), about[[j]], copies)
  })
  n_bins <- vapply(resid, function(r) ncol(r[[test]]$join), 1L)
  tested <- which(n_bins >= .item_fit_min_bins)
  reference <- vector("list", length(resid))
  if (length(tested)) {
    reference[tested] <- if (drawn) {
      .item_fit_reference_drawn(resid[tested], test = test, N = N, n_ref = n_ref)
    } else {
      lapply(resid[tested], .item_fit_reference_normal, n_ref = n_ref, n_largest = n_largest)
    }
  }
  items <- lapply(seq_along(resid), function(j) {
    if (j %in% tested) {
      .item_fit_result(about[[j]], resid[[j]], reference[[j]], test)
    } else {
      .item_fit_no_result(about[[j]], n_bins = n_bins[j], n_largest = n_largest)
    }
  })
  list(items = items, factor = lv)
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
#'   ordinal one also `tau`, `scores`, `prob` (nodes x categories) and `rare`, the probability of another answer than the
#'   most probable one; `sd`, a lower bound of the posterior SD of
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
      mean = p$mu, var = rowSums(p$probs * outer(-p$mu, sc, `+`)^2),
      rare = 1 - do.call(pmax, as.data.frame(p$probs)), tau = tau, scores = sc,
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

#' Join bins in which the model is almost certain of the answer
#'
#' As cells of a chi-square test with a small expected count. As long as a bin has fewer than `least` expected rare answers,
#' the one with the fewest is joined with that neighbour that has fewer.
#'
#' @param rare Expected number of rare answers per bin.
#' @param least Smallest number.
#' @return Number of the new bin of every bin: 1, 1, 2, ...
#' @noRd
#' @keywords internal
.item_fit_join <- function(rare, least) {
  new <- seq_along(rare)
  while (length(rare) > 1L && min(rare) < least) {
    b    <- which.min(rare)
    near <- intersect(c(b - 1L, b + 1L), seq_along(rare))
    a    <- min(b, near[which.min(rare[near])])               # bins a and a + 1 become one
    rare[a] <- rare[a] + rare[a + 1L]
    rare    <- rare[-(a + 1L)]
    new     <- new - (new > a)
  }
  new
}

#' Residuals of an item in the bins of both statistics
#'
#' @param d Projected contributions in the 20 bins: `sim`, one row per simulated case, and `sum` over the observed cases.
#' @param about `.item_fit_describe()` of the item.
#' @param copies Number of simulated cases per observed one.
#' @return List: `sim` as in `d`; `cov`, covariance matrix of the sums in the 20 bins over as many cases as observed; `sum` and `max`, for
#'   each statistic a list with `join`, matrix 20 bins x bins of the statistic that adds up what is joined, `total`, the
#'   residuals of the observed cases in the bins of the statistic, and `v`, their variances given x, or `sd`, the standard deviations
#'   of the projected residuals.
#' @noRd
#' @keywords internal
.item_fit_residuals <- function(d, about, copies) {
  least <- max(.item_fit_min_observed, .item_fit_min_simulated / copies)
  pairs <- rep(seq_len(.item_fit_proj_bins / 2L), each = 2L)
  to_matrix <- function(new) outer(new, seq_len(max(new)), `==`) * 1
  join_sum  <- to_matrix(.item_fit_join(as.vector(rowsum(about$rare, pairs)), least)[pairs])
  join_max  <- to_matrix(.item_fit_join(about$rare, least))
  list(
    sim = d$sim,
    cov = crossprod(d$sim) / copies,                          # not centred: the expectation is 0 in the model
    sum = list(join = join_sum, total = drop(d$sum %*% join_sum), v = drop(about$var %*% join_sum)),
    max = list(join = join_max, total = drop(d$sum %*% join_max), sd = sqrt(colSums((d$sim %*% join_max)^2) / copies))
  )
}

#' Statistic "sum" for every row of a matrix of residuals: sum of the squares, divided by their variances given x
#' @param D Matrix with one column per bin of the statistic.
#' @param v Variances.
#' @noRd
#' @keywords internal
.item_fit_stat_sum <- function(D, v) drop(D^2 %*% (1 / v))

#' Statistic "max" for every row of a matrix of residuals: the largest standardized one
#' @param D Matrix with one column per bin of the statistic.
#' @param sd Standard deviations.
#' @noRd
#' @keywords internal
.item_fit_stat_max <- function(D, sd) do.call(pmax, lapply(seq_along(sd), function(b) abs(D[, b]) / sd[b]))

#' Reference of "sum" in large groups: normal draws with the covariance matrix of the residuals
#'
#' @param resid `.item_fit_residuals()`.
#' @param n_ref Number of draws.
#' @param n_largest Number of them for the band of the plot.
#' @return List: `statistic`, n_ref values of the statistic; `largest`, the first n_largest values of
#'   the statistic "max", for the band of item_fit_plot().
#' @noRd
#' @keywords internal
.item_fit_reference_normal <- function(resid, n_ref, n_largest) {
  e <- eigen(resid$cov, symmetric = TRUE)
  D <- matrix(stats::rnorm(n_ref * .item_fit_proj_bins), n_ref) %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  list(statistic = .item_fit_stat_sum(D %*% resid$sum$join, resid$sum$v),
       largest   = .item_fit_stat_max(D[seq_len(n_largest), ] %*% resid$max$join, resid$max$sd))
}

#' Reference of both tests: sums over N cases that are drawn from the simulated ones
#'
#' The sums of ordinal items are skewed in the outer bins. With normal draws the smallest p-values would be too small
#' for Holm's correction: for "max" also with 1000 cases (dev/simulations/item-fit-confirm/README.md, "After the run"), for "sum"
#' see `.item_fit_max_drawn`.
#'
#' @param resid List with the residuals of the items of the latent variable. They share the drawn cases.
#' @param test `"sum"` or `"max"`.
#' @param N Number of observed cases.
#' @param n_ref Number of sums.
#' @return List with one element per item, as `.item_fit_reference_normal()`; `largest` has n_ref values.
#' @noRd
#' @keywords internal
.item_fit_reference_drawn <- function(resid, test, N, n_ref) {
  n_cases <- nrow(resid[[1L]]$sim)
  # The mean over the simulated cases is not exactly 0, as it is in the model
  z <- lapply(resid, function(r) r$sim - rep(colMeans(r$sim), each = n_cases))
  statistic <- largest <- matrix(0, n_ref, length(resid))
  # In blocks, so that no vector has more than about 5 million elements
  block <- max(1L, as.integer(5e6 / N))
  for (rows in split(seq_len(n_ref), (seq_len(n_ref) - 1L) %/% block)) {
    at <- sample.int(n_cases, N * length(rows), replace = TRUE)
    for (j in seq_along(resid)) {
      r <- resid[[j]]
      # Sums in the 20 bins, one row per sum over N cases
      D <- vapply(seq_len(.item_fit_proj_bins), function(b) colSums(matrix(z[[j]][at, b], N)), numeric(length(rows)))
      D <- matrix(D, length(rows))
      largest[rows, j]   <- .item_fit_stat_max(D %*% r$max$join, r$max$sd)
      statistic[rows, j] <- if (test == "sum") .item_fit_stat_sum(D %*% r$sum$join, r$sum$v) else largest[rows, j]
    }
  }
  lapply(seq_along(resid), function(j) list(statistic = statistic[, j], largest = largest[, j]))
}

# Results of an item ---------------------------------------------------------------------

#' Number of cases and RMSD of an item, and what the model expects in the 20 bins
#'
#' The RMSD is the usual one of large-scale assessments: root of the mean squared distance between the curve of
#' the posterior means and that of the model, over the distribution of the latent variable. Without projection.
#'
#' @param model `.item_fit_one_factor()`.
#' @param j Number of the item.
#' @param y Its observed data.
#' @param w `.item_fit_posterior()` of the observed data.
#' @return List: `n`, cases with the item; `rmsd`; per bin `cases`, the number of these cases given their answers, and as the
#'   model expects them `model_cases`, `model_sum` (sum of the expected values), `var` (variance of the residuals given x) and
#'   `rare` (number of other answers than the most probable one).
#' @noRd
#' @keywords internal
.item_fit_describe <- function(model, j, y, w) {
  item <- model$items[[j]]
  seen <- !is.na(y)
  w    <- w[seen, , drop = FALSE]
  at_x <- colSums(w)
  # sum_i w_iq (y_i - E(y | x_q)) / sum_i w_iq; nodes far from all cases can have weights of exactly 0
  d <- drop(crossprod(w, .item_fit_values(item, y[seen]))) / at_x - item$mean
  d[at_x == 0] <- 0
  expected <- function(at_x) sum(seen) * drop(crossprod(model$share, model$phi * at_x))
  list(n = sum(seen), rmsd = sqrt(sum(model$phi * d^2)), cases = drop(crossprod(model$share, at_x)),
       model_cases = expected(1), model_sum = expected(item$mean), var = expected(item$var),
       # Continuous items have no rare answers, and their bins are never joined
       rare = if (item$ordinal) expected(item$rare) else rep(Inf, .item_fit_proj_bins))
}

#' Result of an item: statistic, p-value and bins
#'
#' The mean residual of a bin is the sum divided by the number of cases. A skewed latent variable can leave a bin almost without
#' cases, and its mean would stretch the axis of the plot. The sums are therefore divided by at least half of the number of
#' cases that the model expects. `resid / se` does not depend on this.
#'
#' @param about `.item_fit_describe()`.
#' @param resid `.item_fit_residuals()`.
#' @param reference Its element of the reference.
#' @param test `"sum"` or `"max"`.
#' @return List: `n`, `n_bins`, `rmsd`, `statistic`, `p_value`; `bins`, data frame with the columns of the attribute
#'   `lavdiag_item_fit_bins` from `bin` on; `largest`, see `.item_fit_reference_normal()`.
#' @noRd
#' @keywords internal
.item_fit_result <- function(about, resid, reference, test) {
  statistic <- if (test == "sum") {
    .item_fit_stat_sum(matrix(resid$sum$total, 1L), resid$sum$v)
  } else {
    .item_fit_stat_max(matrix(resid$max$total, 1L), resid$max$sd)
  }
  shown <- resid$max
  joined <- function(x) drop(x %*% shown$join)
  n       <- joined(about$cases)
  divisor <- pmax(n, joined(about$model_cases) / 2)
  # Number of the 20 bins up to the upper limit of every bin
  upper   <- cumsum(colSums(shown$join))
  limits  <- stats::qnorm(c(0, upper) / .item_fit_proj_bins)
  list(
    n         = about$n,
    n_bins    = ncol(resid[[test]]$join),
    rmsd      = about$rmsd,
    statistic = statistic,
    p_value   = (1 + sum(reference$statistic >= statistic)) / (1 + length(reference$statistic)),
    bins      = data.frame(bin = seq_along(n), from = limits[-length(limits)], to = limits[-1L], n = n,
                           expected = joined(about$model_sum) / joined(about$model_cases),
                           resid = shown$total / divisor, se = shown$sd / divisor),
    largest   = reference$largest
  )
}

#' Result of an item without a test
#' @param about `.item_fit_describe()`.
#' @param n_bins Number of bins, `NA` if its latent variable has no test.
#' @param n_largest Length of `largest` in the other results.
#' @return As `.item_fit_result()`, with `NA` and without bins.
#' @noRd
#' @keywords internal
.item_fit_no_result <- function(about, n_bins, n_largest) {
  list(n = about$n, n_bins = n_bins, rmsd = about$rmsd, statistic = NA_real_, p_value = NA_real_,
       bins = data.frame(bin = integer(), from = numeric(), to = numeric(), n = numeric(), expected = numeric(),
                         resid = numeric(), se = numeric()),
       largest = rep(NA_real_, n_largest))
}

# Warnings -------------------------------------------------------------------------------

#' Warn about latent variables without a test because of an item without residual variance
#' @param factors Latent variables of all groups: `.gid`, `lv`, `sd` and `worst`.
#' @param info `model_info()` of the fit.
#' @noRd
#' @keywords internal
.item_fit_warn_no_variance <- function(factors, info) {
  bad <- factors[factors$sd < .item_fit_min_sd, ]
  if (!nrow(bad)) return(invisible(NULL))
  rlang::warn(paste0(
    "item_fit(): an item has almost no residual variance, so the items of its latent variable are not tested ",
    "(NA): ", paste0(bad$worst, " of ", .item_fit_name_in_group(bad$lv, bad$.gid, info), collapse = ", "), "."
  ))
}

#' Warn about items without a test because nearly all cases are expected to give the same answer
#' @param item,gid Names and groups of the items.
#' @param info `model_info()` of the fit.
#' @noRd
#' @keywords internal
.item_fit_warn_few_bins <- function(item, gid, info) {
  if (!length(item)) return(invisible(NULL))
  rlang::warn(paste0(
    "item_fit(): the model expects nearly all cases to give the same answer, so the curve cannot be tested (NA): ",
    paste(.item_fit_name_in_group(item, gid, info), collapse = ", "), "."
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
