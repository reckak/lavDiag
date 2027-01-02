# Expected share of flagged items for variants of the test of item_fit(), without random datasets. Writes expected.csv.
#
#   Rscript dev/simulations/item-fit-robustness/expected.R          # the table, with 4 processes
#   Rscript dev/simulations/item-fit-robustness/expected.R check    # checks of the calculation
#
# Run from the repository root. Needs lavaan, pkgload and parallelly; lavDiag is loaded from the working tree. SIM_ROOT:
# directory of the table (default: the one of this file).
#
# The models are so small that all answer patterns of the ordinal items can be listed. Their probabilities in the population
# come from numerical integration over the factor x, and the estimates are those of lavaan for the population. Continuous items
# have weighted cases instead of patterns, whose moments are those of the population (ex_cases()).
#
# Case i contributes d_ijb to the residual of item j in bin b = 1, ..., 20, and the test uses what is left after a projection on
# a basis B: d* = d - B E(B'B)^- E(B'd), expectations in the fitted model. The variants differ in B:
#   normal  B = S, the scores of the item parameters: the present test (R/item_fit_projection.R), which takes x as normal
#   free    B = S and the posterior probabilities of the 20 bins, so that the distribution of x does not matter (Ma & Genton,
#           2010, Section 3.1, pp. 480-481). Two small steps of the parameters of ordinal items come first (ex_step());
#           continuous items have a closed form (ex_continuous())
#   checked the result of `free` if a test of the distribution of x rejects at .05, otherwise that of `normal`. This first test
#           compares the posterior probabilities of the bins, projected on S, with the shares that the model expects (the
#           "posterior residuals" of Monroe, 2021, pp. 377-380, which are at single points of x)
#   checked20, checked34  for comparison: the first test at .20, or a test of skewness and kurtosis at .05 (ex_two_stage())
# own_ and all_: the posterior distribution of a factor given its own items or, with two factors, given all items.
#
# Sums of d* over N cases are about normal: mean N mu and covariance matrix N V in the population, 0 and N V0 in the reference.
# The rate is P(T > .95 quantile of the reference), from EX_DRAWS normal draws. Bins with rare answers are not joined. The
# two-stage variants need joint draws of the sums of the first test, of `normal` and of `free`; the critical values are those of
# the single tests.
#
# expected.csv, one row per part, condition, N, variant and group of items: `sum` and `max` are the mean rates of the items,
# `sum_largest` the largest rate of a single item with "sum". Empty: does not apply, or nothing is left of the residuals.

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))    # fc_*(): models, thresholds, curves, shapes

EX_DIR     <- file.path("dev", "simulations", "item-fit-robustness")
EX_DRAWS   <- 200000L                            # with 20,000 the critical value gave rates up to .009 too high
EX_SEED    <- 20270102L
EX_CASES   <- 200000L                             # size of the "dataset" with the expected frequencies, for lavaan
EX_WORKERS <- 4L
EX_MODELS  <- c(FC_MODELS, list(
  two06 = list(loading = rep(c(0.7, 0.5, 0.8), 2L), factor = rep(1:2, each = 3L)),
  two08 = list(loading = rep(c(0.7, 0.5, 0.8, 0.6), 2L), factor = rep(1:2, each = 4L))
))

# Population --------------------------------------------------------------------------

# Shapes of x as functions of a standard normal variable z. The tails are computed on the side where they are precise
EX_SHAPES <- list(
  normal  = identity,
  skew1   = fc_skew1,
  skew157 = fc_mixture,
  skew2   = function(z) -stats::pnorm(z, lower.tail = FALSE, log.p = TRUE) - 1,
  heavy   = function(z) -sign(z) * stats::qt(stats::pnorm(-abs(z)), 5) * sqrt(3 / 5)
)

# Nodes x and weights w of a factor with mean 0 and variance 1. Three more shapes are mixtures: `flat` of Woods & Thissen
# (2006, p. 288), `bottom` with a quarter of the persons in one point, and `groups`, three groups with the skewness and the
# kurtosis of a normal distribution, which a test of these two cannot see
ex_factor <- function(shape, step = 0.05) {
  z <- seq(-8, 8, by = step)
  w <- stats::dnorm(z) / sum(stats::dnorm(z))
  f <- switch(shape,
    flat   = list(x = c(-0.695 + 0.718 * z, 0.695 + 0.720 * z), w = c(w, w) / 2),
    bottom = list(x = c(-2.5, z), w = c(0.25, 0.75 * w)),
    groups = list(x = c(-1.5 + 0.5 * z, 0.5 * z, 1.5 + 0.5 * z), w = c(w, 4 * w, w) / 6),
    list(x = EX_SHAPES[[shape]](z), w = w)
  )
  x <- f$x - sum(f$w * f$x)
  list(x = x / sqrt(sum(f$w * x^2)), w = f$w)
}

# Two factors: the nodes x of both, and the matrix w of the weights of their pairs. The normal variables behind them get the
# correlation with which the factors correlate `cor`
ex_two_factors <- function(shape, cor, step = 0.05) {
  x <- ex_factor(shape, step)$x
  z <- seq(-8, 8, by = step)
  weights <- function(rho) {
    w <- exp(-(outer(z^2, z^2, `+`) - 2 * rho * outer(z, z)) / (2 * (1 - rho^2)))
    w / sum(w)
  }
  rho <- if (cor == 0) 0 else {
    stats::uniroot(function(r) sum(weights(r) * outer(x, x)) - cor, c(0, 0.95), tol = 1e-9)$root
  }
  list(x = x, w = weights(rho))
}

# Items of a condition: loading, curve of the latent response and thresholds
ex_items <- function(cond) {
  l   <- EX_MODELS[[cond$model]]$loading
  bad <- fc_misfits(cond$type, list(cond = "expected.R", kind = cond$kind, loading = cond$loading, size = 0.10))
  lapply(seq_along(l), function(j) {
    f <- if (j %in% bad$item) fq_curve(cond$kind, bad$amplitude, l[j]) else fq_curve("quadratic", 0, l[j])
    list(l = l[j], f = f, tau = fc_tau(cond$type, j))
  })
}

# Probabilities of the categories of an item, nodes x categories
ex_prob <- function(item, x) {
  p <- stats::pnorm(outer(-item$f(x), item$tau, `+`) / sqrt(1 - item$l^2))
  cbind(p, 1) - cbind(0, p)
}

# All patterns of J items with K categories; with `missing` every item but the first can be NA as well
ex_patterns <- function(J, K, missing = FALSE) {
  rest <- if (missing) c(seq_len(K), NA) else seq_len(K)
  y <- as.matrix(expand.grid(c(list(seq_len(K)), rep(list(rest), J - 1L)), KEEP.OUT.ATTRS = FALSE))
  dimnames(y) <- list(NULL, paste0("y", seq_len(J)))
  y
}

# P(pattern | x), nodes x patterns, from the matrices of ex_prob(). Missing answers have the probability 1
ex_likelihood <- function(prob, y) {
  like <- matrix(1, nrow(prob[[1L]]), nrow(y))
  for (j in seq_along(prob)) {
    seen <- !is.na(y[, j])
    like[, seen] <- like[, seen] * prob[[j]][, y[seen, j]]
  }
  like
}

# Logit of the probability that an answer is missing, per category of item 1, which is complete
ex_missing_logit <- function(missing, K) {
  slope <- c(mcar = 0, mar = 1, mar_steep = 2, mar_listwise = 1)[[missing]]
  if (missing == "mcar") rep(stats::qlogis(0.3), K) else stats::qlogis(0.25) + slope * seq(-1.1, 0.7, length.out = K)
}

#' Patterns of the ordinal items of one factor in the population
#'
#' @return List: `y`, patterns; `p`, their probabilities; `share`, the probability of the missing cells of the pattern, which
#'   the fitted model takes as independent of the answers; `kept`, share of the cases that listwise deletion leaves.
ex_population <- function(cond) {
  items <- ex_items(cond)
  K     <- length(items[[1L]]$tau) + 1L
  x     <- ex_factor(cond$shape)
  some  <- !is.na(cond$missing)
  y     <- ex_patterns(length(items), K, missing = some)
  p     <- drop(x$w %*% ex_likelihood(lapply(items, ex_prob, x$x), y))
  if (!some) return(list(y = y, p = p, share = rep(1, nrow(y)), kept = 1))
  q      <- stats::plogis(ex_missing_logit(cond$missing, K))[y[, 1L]]
  n_miss <- rowSums(is.na(y))
  p      <- p * q^n_miss * (1 - q)^(ncol(y) - 1L - n_miss)
  if (cond$missing == "mar_listwise") {
    full <- n_miss == 0
    return(list(y = y[full, ], p = p[full] / sum(p[full]), share = rep(1, sum(full)), kept = sum(p[full])))
  }
  cells <- drop(is.na(y) %*% 2^seq_len(ncol(y)))
  list(y = y, p = p, share = stats::ave(p, cells, FUN = sum), kept = 1)
}

# Estimates ---------------------------------------------------------------------------

# Parameters in the form of .pv_group_params(), from a fit to `...`
ex_fit <- function(model, ...) {
  f      <- EX_MODELS[[model]]$factor
  syntax <- paste0("f", unique(f), " =~ ", tapply(paste0("y", seq_along(f)), f, paste, collapse = " + "), collapse = "\n")
  fit    <- lavaan::cfa(syntax, std.lv = TRUE, se = "none", test = "none", baseline = FALSE, h1 = FALSE, ...)
  if (!lavaan::lavInspect(fit, "converged") || !lavaan::lavInspect(fit, "post.check")) stop("No proper solution.")
  raw <- fi_params(fit)
  list(L = raw$lambda, nu = raw$nu, Theta = raw$theta, tau = raw$tau, ord = rep(!is.null(raw$tau), length(f)),
       alpha = raw$alpha, Phi = raw$phi)
}
# WLSMV with the expected frequencies of the patterns
ex_fit_ordinal <- function(model, y, p) {
  d <- as.data.frame(y[rep(seq_along(p), round(EX_CASES * p)), ])
  ex_fit(model, data = d, ordered = names(d), missing = if (anyNA(d)) "pairwise" else "listwise")
}

# The one-factor model of the package for factor f
ex_model <- function(par, f = 1L) {
  .item_fit_one_factor(par, f, which(par$L[, f] != 0), lapply(par$tau, function(t) seq_len(length(t) + 1L)))
}

# Contributions and projection --------------------------------------------------------

# Means and cross-products of the columns of z, whose rows have the weights p
ex_moments <- function(z, p) list(mean = drop(p %*% z), cross = crossprod(z, z * p))

# What is left of the columns `d` of z after the projection on the columns `basis`. m0: ex_moments() in the fitted model; v: what
# the squares of the sums are divided by in "sum". List: `K` with d* = z K; `mean0` and `V0`, mean and covariance matrix in the
# model; `v`; `left`, the share of the variance in the model that the projection leaves
ex_project <- function(m0, d, basis, v = NULL) {
  K <- matrix(0, length(m0$mean), length(d))
  K[cbind(d, seq_along(d))] <- 1
  K[basis, ] <- -.item_fit_inverse(m0$cross[basis, basis]) %*% m0$cross[basis, d]
  V0 <- crossprod(K, m0$cross %*% K)
  list(K = K, mean0 = drop(m0$mean %*% K), V0 = V0, v = v, left = sum(diag(V0)) / sum(diag(m0$cross)[d]))
}
# Mean and covariance matrix of z K in the population. m1: ex_moments() there
ex_actual <- function(K, m1) {
  mean <- drop(m1$mean %*% K)
  list(mean = mean, V = crossprod(K, m1$cross %*% K) - tcrossprod(mean))
}
ex_bins <- function(j) 20L * (j - 1L) + 1:20      # columns of item j

#' Tests of one factor that use its own items
#'
#' @param z List of matrices with one row per case: `d`, `S`, residuals of all items and scores for `normal`; `bins`, posterior
#'   probabilities of the bins minus their expectations; `moments`, posterior expectations of the Hermite polynomials of degree 3
#'   and 4; `d_free`, `basis`, residuals and basis for `free`.
#' @return Numbers of the columns of each matrix in cbind() of all.
ex_columns <- function(z) {
  n <- vapply(z, ncol, 1L)
  split(seq_len(sum(n)), factor(rep(names(n), n), names(n)))
}
#' @param at ex_columns(). @param m0,m0_free ex_moments() of all columns in the model of `normal` and in that of `free`, which has
#'   other parameters after the steps. @param m1 The same in the population. @param v,v_free ex_variances() of both models.
#' @param share Expected shares of the bins.
#' @return List: `own_normal` and `own_free`, one element per item with ex_project() and ex_actual(); `joint`, one element per item
#'   with the tests `bins`, `moments`, `own_normal` and `own_free`, the joint `mean` and `V` of their sums, and `test`, the test
#'   that a column of V belongs to.
ex_tests <- function(at, m0, m0_free, m1, v, v_free, share) {
  first <- list(bins = ex_project(m0, at$bins, at$S, share), moments = ex_project(m0, at$moments, at$S))
  joint <- lapply(seq_len(ncol(v)), function(j) {
    tests <- c(first, list(own_normal = ex_project(m0, at$d[ex_bins(j)], at$S, v[, j]),
                           own_free   = ex_project(m0_free, at$d_free[ex_bins(j)], at$basis, v_free[, j])))
    all <- ex_actual(do.call(cbind, lapply(tests, `[[`, "K")), m1)
    c(list(tests = lapply(tests, `[`, c("mean0", "V0", "v", "left"))), all,
      list(test = rep(names(tests), vapply(tests, function(t) ncol(t$K), 1L))))
  })
  single <- function(name) lapply(joint, function(i) {
    own <- i$test == name
    c(i$tests[[name]], list(mean = i$mean[own], V = i$V[own, own]))
  })
  list(own_normal = single("own_normal"), own_free = single("own_free"), joint = joint)
}

# Variances given x of the residuals of all items of a model, bins x items
ex_variances <- function(model) vapply(model$items, function(i) drop(crossprod(model$share, model$phi * i$var)), numeric(20L))

# Posterior probabilities of the bins minus their expectations, and posterior expectations of x^3 - 3 x and x^4 - 6 x^2 + 3
ex_first <- function(model, w) {
  x <- model$x
  list(bins = w %*% model$share - rep(ex_share(model), each = nrow(w)), moments = w %*% cbind(x^3 - 3 * x, x^4 - 6 * x^2 + 3))
}
ex_share <- function(model) drop(crossprod(model$share, model$phi))

# Contributions of patterns at the parameters `par`, and their probabilities p0 in the model
ex_contributions <- function(par, pop, f = 1L) {
  model <- ex_model(par, f)
  w     <- .item_fit_posterior(model, pop$y)
  con   <- .item_fit_contributions(model, pop$y, w)
  list(d = do.call(cbind, con$resid), S = con$scores, pi = w %*% model$share, x = w %*% cbind(model$x, model$x^2 - 1),
       first = ex_first(model, w), share = ex_share(model), v = ex_variances(model),
       p0 = pop$share * drop(model$phi %*% ex_likelihood(lapply(model$items, `[[`, "prob"), pop$y)))
}

# What a projection on the columns of b leaves of those of z. The rows have the weights p
ex_residual <- function(z, b, p) z - b %*% (.item_fit_inverse(crossprod(b, b * p)) %*% crossprod(b, z * p))

# One step of the item parameters towards the solution of an estimating equation that does not depend on the distribution
# of x. E(x) and E(x^2 - 1) in the basis make the two directions of the scores that only shift or stretch x exactly 0, and the
# generalized inverse leaves them out. They are removed first: the probabilities of the bins are nearly collinear, and in one
# projection on everything the remainder of the two directions can be as large as the limit of the generalized inverse
ex_step <- function(par, pop) {
  s <- ex_contributions(par, pop)
  E <- ex_residual(ex_residual(s$S, s$x, s$p0), ex_residual(s$pi, s$x, s$p0), s$p0)
  move <- drop(.item_fit_inverse(crossprod(E, E * s$p0)) %*% crossprod(E, pop$p))
  at <- 0L
  for (j in seq_along(par$tau)) {                 # columns of an item: thresholds, loading
    K <- length(par$tau[[j]]) + 1L
    par$tau[[j]] <- par$tau[[j]] + move[at + seq_len(K - 1L)]
    par$L[j, 1L] <- par$L[j, 1L] + move[at + K]
    if (is.unsorted(par$tau[[j]], strictly = TRUE)) stop("The thresholds are not in order after a step.")
    at <- at + K
  }
  par
}

# Tests of the ordinal items of one factor (ex_tests()); `free` at the parameters after the steps
ex_ordinal <- function(par, pop, f = 1L, steps = 2L) {
  new <- par
  for (i in seq_len(steps)) new <- ex_step(new, pop)
  normal <- ex_contributions(par, pop, f)
  free   <- ex_contributions(new, pop, f)
  z  <- c(normal[c("d", "S")], normal$first, list(d_free = free$d, basis = cbind(free$S, free$pi)))
  at <- ex_columns(z)
  z  <- do.call(cbind, z)
  ex_tests(at, ex_moments(z, normal$p0), ex_moments(z, free$p0), ex_moments(z, pop$p), normal$v, free$v, normal$share)
}

# Continuous items --------------------------------------------------------------------

# Points and weights with the moments of N(0, I_n) up to order 5: the centre, points on the axes and on the diagonals of two axes
ex_points <- function(n) {
  axes  <- diag(n)
  pairs <- utils::combn(n, 2L)
  diagonals <- rbind(axes[pairs[1L, ], ] + axes[pairs[2L, ], ], axes[pairs[1L, ], ] - axes[pairs[2L, ], ])
  list(x = rbind(0, sqrt(n + 2) * rbind(axes, -axes), sqrt((n + 2) / 2) * rbind(diagonals, -diagonals)),
       w = c(2 / (n + 2), rep((4 - n) / (2 * (n + 2)^2), 2L * n), rep(1 / (n + 2)^2, 2L * n * (n - 1L))))
}

#' Weighted cases with continuous items
#'
#' The posterior distribution of x depends on the answers only through the Bartlett score T. Given T, contributions and scores
#' are polynomials of degree 2 in the answers, and ex_points() gives their means and cross-products exactly. The direction of
#' T gets a fine grid.
#'
#' @param x Nodes and weights of the factor. @param mu Expected answers at the nodes, nodes x items. @param t Error variances.
#' @param par Fitted parameters, which define T.
#' @return List of blocks with the cases `y` and their weights `p`.
ex_cases <- function(x, mu, t, par) {
  J <- length(t)
  g <- seq(-6, 6, by = 0.5)
  e <- ex_points(J - 1L)
  # Orthogonal axes of the standardized errors, the first one in the direction of T
  Q   <- qr.Q(qr(cbind(sqrt(t) * par$L[, 1L] / diag(par$Theta), diag(J))))[, seq_len(J)]
  row <- expand.grid(g = seq_along(g), e = seq_along(e$w))
  error  <- tcrossprod(cbind(g[row$g], e$x[row$e, ]), Q) * rep(sqrt(t), each = nrow(row))
  weight <- (stats::dnorm(g) / sum(stats::dnorm(g)))[row$g] * e$w[row$e]
  lapply(split(seq_along(x$w), (seq_along(x$w) - 1L) %/% 20L), function(q) {
    at <- rep(q, each = nrow(row))
    y  <- mu[at, ] + error[rep(seq_len(nrow(row)), length(q)), ]
    list(y = y, p = x$w[at] * rep(weight, length(q)))
  })
}

# The columns of ex_tests() for continuous items. `free`: the Bartlett score T is a sufficient statistic for x, so that the answers
# minus their expectation given T, e_j = y_j - m_j - l_j T, do not depend on the distribution of x
ex_continuous <- function(model, y) {
  w    <- .item_fit_posterior(model, y)
  con  <- .item_fit_contributions(model, y, w)
  pick <- function(what) vapply(model$items, `[[`, 0, what)
  l    <- pick("l")
  t    <- pick("t")
  r    <- y - rep(pick("m"), each = nrow(y))
  info <- sum(l^2 / t)
  T    <- drop(r %*% (l / t)) / info
  e    <- r - outer(T, l)
  in_bin <- w %*% model$share
  c(list(d = do.call(cbind, con$resid), S = con$scores), ex_first(model, w),
    list(d_free = do.call(cbind, lapply(seq_along(l), function(j) e[, j] * in_bin)),
         basis  = cbind(e, e * T, e^2 - rep(t - l^2 / info, each = nrow(y)))))
}
# Tests from weighted cases of the fitted model and of the population, lists of blocks with `y` and `p`
ex_from_cases <- function(model, fitted, actual) {
  moments <- function(cases) Reduce(ex_add, lapply(cases, function(b) ex_moments(do.call(cbind, ex_continuous(model, b$y)), b$p)))
  m0 <- moments(fitted)
  v  <- ex_variances(model)
  ex_tests(ex_columns(ex_continuous(model, fitted[[1L]]$y[1:2, ])), m0, m0, moments(actual), v, v, ex_share(model))
}

ex_add <- function(a, b) Map(`+`, a, b)

# Curves of the population at the nodes, nodes x items, the estimates of the closest linear model, and the error variances
ex_linear <- function(cond, step = 0.1) {
  items <- ex_items(cond)
  x     <- ex_factor(cond$shape, step)
  mu    <- vapply(items, function(i) i$f(x$x), x$x)
  t     <- 1 - vapply(items, `[[`, 0, "l")^2
  m     <- drop(x$w %*% mu)
  cov   <- crossprod(mu, mu * x$w) - tcrossprod(m) + diag(t)
  dimnames(cov) <- rep(list(paste0("y", seq_along(m))), 2L)
  names(m) <- colnames(cov)
  par <- ex_fit(cond$model, sample.cov = cov, sample.mean = m, sample.nobs = EX_CASES, sample.cov.rescale = FALSE,
                meanstructure = TRUE, correlation = FALSE)
  list(x = x, mu = mu, t = t, par = par)
}

# Tests of the continuous items of one factor (ex_tests())
ex_closed_form <- function(pop, step = 0.1) {
  normal <- ex_factor("normal", step)
  fitted <- ex_cases(normal, outer(normal$x, pop$par$L[, 1L]) + rep(pop$par$nu, each = length(normal$x)),
                     diag(pop$par$Theta), pop$par)
  ex_from_cases(ex_model(pop$par), fitted, ex_cases(pop$x, pop$mu, pop$t, pop$par))
}

# Two factors -------------------------------------------------------------------------

# Patterns `y` of the items of one factor, the same for both, and the matrix `p` of the probabilities of their pairs
ex_population_two <- function(cond) {
  items <- ex_items(cond)
  f     <- EX_MODELS[[cond$model]]$factor
  x     <- ex_two_factors(cond$shape, cond$cor)
  y     <- ex_patterns(sum(f == 1L), length(items[[1L]]$tau) + 1L)
  like  <- lapply(1:2, function(k) ex_likelihood(lapply(items[f == k], ex_prob, x$x), y))
  list(y = y, p = crossprod(like[[1L]], x$w %*% like[[2L]]))
}
ex_fit_two <- function(cond, pop) {
  n <- nrow(pop$y)
  y <- cbind(pop$y[rep(seq_len(n), n), ], pop$y[rep(seq_len(n), each = n), ])
  colnames(y) <- paste0("y", seq_len(ncol(y)))
  ex_fit_ordinal(cond$model, y, as.vector(pop$p))
}

# ex_tests() of both factors, without the steps of the parameters, and `all_normal` and `all_free`. The items of factor 1 come first
ex_two <- function(par, pop) {
  n   <- nrow(pop$y)
  own <- lapply(1:2, function(f) {
    p <- if (f == 1L) rowSums(pop$p) else colSums(pop$p)
    ex_ordinal(par, list(y = pop$y, p = p, share = rep(1, n)), f, steps = 0L)
  })

  rho   <- par$Phi[1L, 2L]
  model <- lapply(1:2, function(f) ex_model(par, f))
  x     <- model[[1L]]$x
  if (!identical(x, model[[2L]]$x)) stop("The factors have different nodes.")
  like  <- lapply(model, function(m) ex_likelihood(lapply(m$items, `[[`, "prob"), pop$y))
  squares <- outer(x^2, x^2, `+`)
  prior   <- exp(-(squares - 2 * rho * outer(x, x)) / (2 * (1 - rho^2)))
  prior   <- prior / sum(prior)
  # Derivative of the logarithm of the bivariate normal density with respect to the correlation
  slope   <- rho / (1 - rho^2) + ((1 + rho^2) * outer(x, x) - rho * squares) / (1 - rho^2)^2
  p0      <- as.vector(crossprod(like[[1L]], prior %*% like[[2L]]))
  S_rho   <- as.vector(crossprod(like[[1L]], (prior * slope) %*% like[[2L]])) / p0

  a <- rep(seq_len(n), n)                         # pattern of factor 1 and of factor 2 in every pair
  b <- rep(seq_len(n), each = n)
  # Posterior distribution of one factor, the other one integrated out
  w <- list(like[[1L]][, a] * (prior %*% like[[2L]])[, b], like[[2L]][, b] * (prior %*% like[[1L]])[, a])
  w <- lapply(w, function(w) t(w) / p0)
  con <- Map(function(m, w, rows) .item_fit_contributions(m, pop$y[rows, ], w), model, w, list(a, b))
  d <- do.call(cbind, lapply(con, function(k) do.call(cbind, k$resid)))
  S <- cbind(con[[1L]]$scores, con[[2L]]$scores, S_rho)
  z <- cbind(d, S, w[[1L]] %*% model[[1L]]$share, w[[2L]] %*% model[[2L]]$share)
  v <- do.call(cbind, lapply(model, ex_variances))
  m0 <- ex_moments(z, p0)
  m1 <- ex_moments(z, as.vector(pop$p))
  project <- function(basis) lapply(seq_len(ncol(v)), function(j) {
    test <- ex_project(m0, ex_bins(j), basis, v[, j])
    c(test, ex_actual(test$K, m1))
  })
  c(Map(c, own[[1L]], own[[2L]]),
    list(all_normal = project(ncol(d) + seq_len(ncol(S))), all_free = project(seq(ncol(d) + 1L, ncol(z)))))
}

# Rates -------------------------------------------------------------------------------

# The same draws for every item, variant and distribution, so that differences between rates are not due to the draws. The joint
# sums of the two-stage variants need more columns; the first 20 are the same
ex_draws <- function(n = EX_DRAWS, columns = 20L) {
  set.seed(EX_SEED, "Mersenne-Twister", "Inversion", "Rejection")
  matrix(stats::rnorm(n * columns), n)
}
ex_root <- function(V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}

# "sum" and "max" for every row of D, sums of the projected residuals of a test (ex_project())
ex_statistics <- function(test, D) {
  pairs <- outer(rep(1:10, each = 2L), 1:10, `==`) * 1
  sd    <- sqrt(pmax(diag(test$V0), 0))
  use   <- sd > 1e-8 * max(sd)
  cbind(sum = .item_fit_stat_sum(D %*% pairs, drop(test$v %*% pairs)), max = .item_fit_stat_max(D[, use], sd[use]))
}
ex_above <- function(x, limit) x > rep(limit, each = nrow(x))
# Critical values: of "sum" and "max", and of the first test at .05 and .20
ex_limits <- function(test, draws) {
  apply(ex_statistics(test, draws %*% ex_root(test$V0)), 2L, stats::quantile, 0.95, names = FALSE)
}
ex_first_limits <- function(test, draws) {
  stats::quantile(.item_fit_stat_sum(draws %*% ex_root(test$V0), test$v), c(0.95, 0.80), names = FALSE)
}

# Rates of "sum" and "max" for one item and N cases. All sums are divided by sqrt(N)
ex_rate <- function(item, N, draws, limits = ex_limits(item, draws)) {
  if (item$left < 1e-6) return(c(sum = NA_real_, max = NA_real_))
  D <- draws %*% ex_root(item$V) + rep(sqrt(N) * item$mean, each = nrow(draws))
  colMeans(ex_above(ex_statistics(item, D), limits))
}

#' Rates of the two-stage variants for one item
#'
#' @param item Element of `joint` of ex_tests(). @param N Numbers of cases.
#' @param draws ex_draws() with at least as many columns as the joint sums.
#' @param limits List: critical values of the tests `own_normal` and `own_free` (ex_limits()) and `bins` (ex_first_limits()).
#' @return Array: rates of "sum", "max" and the `first` test x variants x N.
ex_two_stage <- function(item, N, draws, limits) {
  tests <- item$tests
  out   <- array(NA_real_, c(3L, 3L, length(N)),
                 list(c("sum", "max", "first"), c("own_checked", "own_checked20", "own_checked34"), NULL))
  if (min(tests$own_normal$left, tests$own_free$left) < 1e-6) return(out)
  # Only the directions in which the sums vary, about half of the columns
  e     <- eigen((item$V + t(item$V)) / 2, symmetric = TRUE)
  k     <- which(e$values > 1e-14 * e$values[1L])
  D0    <- draws[, seq_along(k)] %*% (sqrt(e$values[k]) * t(e$vectors[, k]))
  for (i in seq_along(N)) {
    sums   <- function(name) {
      own <- item$test == name
      D0[, own] + rep(sqrt(N[i]) * item$mean[own], each = nrow(D0))
    }
    flags  <- function(name) ex_above(ex_statistics(tests[[name]], sums(name)), limits[[name]])
    normal <- flags("own_normal")
    free   <- flags("own_free")
    bins   <- .item_fit_stat_sum(sums("bins"), tests$bins$v)
    h      <- sums("moments")
    first  <- cbind(bins > limits$bins[1L], bins > limits$bins[2L],
                    rowSums((h %*% solve(tests$moments$V0)) * h) > stats::qchisq(0.95, 2))
    for (s in 1:3) out[, s, i] <- c(colMeans(first[, s] * free + (1 - first[, s]) * normal), mean(first[, s]))
  }
  out
}

# Rate of "sum" without draws, for the checks. The statistic is a quadratic form D'AD of normal variables D, and so a sum of
# lambda_k times a chi-square variable with 1 df and the noncentrality delta_k. Its upper tail follows from its characteristic
# function by numerical integration (Imhof, 1961, Computing the distribution of quadratic forms in normal variables,
# Biometrika, 48, 419-426)
ex_tail <- function(q, form) {
  l <- form$lambda
  f <- function(u) vapply(u, function(u) {
    if (u == 0) return((sum(l * (1 + form$delta)) - q) / 2)
    b     <- 1 + (l * u)^2
    angle <- (sum(atan(l * u) + form$delta * l * u / b) - q * u) / 2
    size  <- prod(b^0.25) * exp(sum(form$delta * (l * u)^2 / b) / 2)
    sin(angle) / (u * size)
  }, 0)
  # integrate() may not reach the tolerance that it aims at, so its estimate of the error decides
  tail <- stats::integrate(f, 0, Inf, subdivisions = 5000L, rel.tol = 1e-7, abs.tol = 1e-7, stop.on.error = FALSE)
  if (!is.finite(tail$value) || tail$abs.error > 1e-4) stop("The tail probability is not precise: ", tail$message)
  0.5 + tail$value / pi
}
# lambda and delta of D'AD for D ~ N(mean, V). Directions in which D hardly varies are left out
ex_form <- function(V, mean, A) {
  e    <- eigen((V + t(V)) / 2, symmetric = TRUE)
  keep <- e$values > 1e-10 * e$values[1L]
  root <- sqrt(e$values[keep])
  P    <- e$vectors[, keep, drop = FALSE]
  R    <- P * rep(root, each = nrow(P))
  g    <- eigen(crossprod(R, A %*% R), symmetric = TRUE)
  use  <- g$values > 1e-9 * g$values[1L]
  list(lambda = g$values[use], delta = drop(crossprod(g$vectors[, use, drop = FALSE], crossprod(P, mean) / root))^2)
}
ex_exact <- function(item, N) {
  pairs <- outer(rep(1:10, each = 2L), 1:10, `==`) * 1
  A     <- pairs %*% (t(pairs) / drop(item$v %*% pairs))
  A     <- A / sum(item$V0 * A)                   # the statistic has the mean 1 in the reference
  ref   <- ex_form(item$V0, numeric(20L), A)
  limit <- stats::uniroot(function(q) ex_tail(q, ref) - 0.05, c(0.2, 20), tol = 1e-7)$root
  ex_tail(limit, ex_form(item$V, sqrt(N) * item$mean, A))
}

# Table -------------------------------------------------------------------------------

# One row per population. `N` is a list, because a population serves all sample sizes of its part
ex_conditions <- function() {
  grid <- function(...) expand.grid(..., KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  one  <- data.frame(model = c("one04", "one04", "one04", "one06", "one06", "one12"),
                     type = c("cont", "ord3v", "ord5v", "cont", "ord3v", "ord2v"))
  two  <- data.frame(model = c("two06", "two08"), type = "ord3v")
  rows <- function(part, models, N, g) {
    empty <- data.frame(shape = "normal", kind = NA_character_, loading = NA_real_, cor = NA_real_, missing = NA_character_)
    g <- cbind(g, empty[setdiff(names(empty), names(g))])[names(empty)]
    x <- cbind(part = part, models[rep(seq_len(nrow(models)), each = nrow(g)), ], g[rep(seq_len(nrow(g)), nrow(models)), ])
    x$N <- rep(list(N), nrow(x))
    x
  }
  kinds <- c("quadratic", "ceiling", "scurve")
  x <- rbind(
    rows("shape", one, c(300, 1000, 5000), grid(shape = c("normal", "skew1", "skew157", "skew2", "flat", "heavy", "bottom",
                                                          "groups"))),
    rows("power", one, 500, grid(loading = c(0.5, 0.8), kind = kinds)),
    rows("two", two, 500, grid(loading = c(0.5, 0.8), kind = kinds, cor = c(0.3, 0.6))),
    rows("two", two, 1000, grid(shape = c("normal", "skew1", "skew157"), cor = c(0.3, 0.6))),
    rows("missing", one[2:3, ], c(1000, 5000), grid(missing = c("mcar", "mar", "mar_steep", "mar_listwise"),
                                                   shape = c("normal", "skew1")))
  )
  rownames(x) <- NULL
  x
}

# ex_tests() or ex_two() for a row of ex_conditions(), and the share of the cases that are analysed
ex_analyse <- function(cond) {
  if (cond$type == "cont") return(list(tests = ex_closed_form(ex_linear(cond)), kept = 1))
  if (cond$part == "two") {
    pop <- ex_population_two(cond)
    return(list(tests = ex_two(ex_fit_two(cond, pop), pop), kept = 1))
  }
  pop <- ex_population(cond)
  list(tests = ex_ordinal(ex_fit_ordinal(cond$model, pop$y, pop$p), pop), kept = pop$kept)
}

# Rows of the table for a row of ex_conditions()
ex_rows <- function(cond) {
  res    <- ex_analyse(cond)
  tests  <- res$tests
  N      <- cond$N[[1L]]
  factor <- EX_MODELS[[cond$model]]$factor
  group  <- if (is.na(cond$kind)) rep("all", length(factor)) else {
    ifelse(factor == 2L, "other factor", ifelse(seq_along(factor) == FC_BAD[[as.character(cond$loading)]], "misfitting", "others"))
  }
  many   <- ex_draws(columns = length(tests$joint[[1L]]$mean))
  draws  <- many[, 1:20]
  single <- setdiff(names(tests), "joint")
  variants <- c("own_normal", "own_free", "own_checked", if (cond$part %in% c("shape", "power")) c("own_checked20", "own_checked34"),
                setdiff(single, c("own_normal", "own_free")))
  empty  <- array(0, c(2L, length(variants), length(N)), list(c("sum", "max"), variants, N))
  # Rates of every item: "sum" and "max" x variants x N x items
  rates  <- vapply(seq_along(factor), function(j) {
    item    <- lapply(tests[single], `[[`, j)
    joint   <- tests$joint[[j]]
    limits  <- lapply(item, ex_limits, draws = draws)
    checked <- ex_two_stage(joint, N * res$kept, many, c(limits, list(bins = ex_first_limits(joint$tests$bins, draws))))
    vapply(seq_along(N), function(i) {
      one <- mapply(ex_rate, item, limits = limits, MoreArgs = list(N = N[i] * res$kept, draws = draws))
      cbind(one, checked[1:2, , i])[, variants]
    }, empty[, , 1L])
  }, empty)

  g <- expand.grid(items = unique(group[order(match(group, c("misfitting", "others")))]), variant = variants, N = N,
                   stringsAsFactors = FALSE)
  values <- do.call(rbind, Map(function(items, variant, N) {
    r    <- matrix(rates[, variant, as.character(N), group == items], 2L, dimnames = list(c("sum", "max"), NULL))
    mean <- rowMeans(r)
    data.frame(n_items = ncol(r), sum = mean[["sum"]], max = mean[["max"]], sum_largest = max(r["sum", ]))
  }, g$items, g$variant, g$N))
  data.frame(cond[c("part", "model", "type", "shape", "kind", "loading", "cor", "missing")], g[c("N", "variant", "items")],
             n_items = values$n_items, round(values[c("sum", "max", "sum_largest")], 3L), row.names = NULL)
}

# Checks ------------------------------------------------------------------------------

ex_check <- function() {
  say <- function(what, value, limit) {
    cat(sprintf("%-4s %-88s %.2g (limit %.2g)\n", if (isTRUE(value <= limit)) "ok" else "FAIL", what, value, limit))
  }
  rows <- ex_conditions()
  pick <- function(...) {
    k <- list(...)
    rows[which(Reduce(`&`, Map(function(n, v) rows[[n]] %in% v, names(k), k)))[1L], ]
  }
  # Fewer draws than in the table: the checks compare rates that share the draws
  draws <- ex_draws(20000L)
  joint_draws <- ex_draws(20000L, 62L)
  rates <- function(v, N = 1000) vapply(v, ex_rate, numeric(2L), N = N, draws = draws)
  # Largest mean of a sum over 1000 cases in the fitted model, in units of the largest SD of a bin. Not exactly 0 with the
  # probabilities of the bins in the basis, because the generalized inverse leaves out some of their combinations
  mean0 <- function(tests) max(vapply(unlist(tests, FALSE), function(i) {
    if (i$left < 1e-6) 0 else sqrt(1000) * max(abs(i$mean0)) / sqrt(max(diag(i$V0)))
  }, 0))

  p <- ex_points(5L)
  say("points: moments of order 2 and 4 of N(0, I)", max(abs(crossprod(p$x, p$x * p$w) - diag(5L)),
      abs(crossprod(p$x^2, p$x^2 * p$w) - 1 - 2 * diag(5L))), 1e-12)
  for (shape in c(names(EX_SHAPES), "flat", "bottom", "groups")) {
    x <- ex_factor(shape)
    cat(sprintf("     shape %-8s skewness %5.2f, excess kurtosis %5.2f, sixth moment %6.2f\n", shape, sum(x$w * x$x^3),
                sum(x$w * x$x^4) - 3, sum(x$w * x$x^6)))
  }

  many <- ex_draws(columns = 62L)                 # as in the table
  for (part in c("shape", "missing", "two")) for (type in if (part == "shape") c("cont", "ord3v") else "ord3v") {
    cond <- pick(part = part, type = type, shape = "normal", kind = NA)
    v    <- ex_analyse(cond)$tests
    joint <- v$joint[[1L]]
    v$joint <- NULL
    say(paste0(part, " ", type, ", normal x: mean of d* in the fitted model"), mean0(v), 1e-3)
    say(paste0(part, " ", type, ", normal x: rates minus .05"), max(abs(unlist(lapply(v, rates)) - 0.05), na.rm = TRUE), 0.004)
    limits <- c(lapply(v[c("own_normal", "own_free")], function(i) ex_limits(i[[1L]], many[, 1:20])),
                list(bins = ex_first_limits(joint$tests$bins, many[, 1:20])))
    first  <- ex_two_stage(joint, 1000, many, limits)["first", , 1L]
    say(sprintf("%s %s, normal x: first tests reject in %s; minus .05, .20, .05", part, type,
                paste(sprintf("%.4f", first), collapse = ", ")), max(abs(first - c(0.05, 0.20, 0.05))), 0.004)
  }

  # The precision of the table: its draws against the exact distribution of "sum", for the misfitting item or item 1
  many <- many[, 1:20]
  for (cond in list(pick(part = "shape", type = "ord3v", shape = "skew1"), pick(part = "power", type = "ord3v"))) {
    v <- ex_analyse(cond)$tests
    j <- if (is.na(cond$kind)) 1L else FC_BAD[[as.character(cond$loading)]]
    N <- if (is.na(cond$kind)) 1000 else 500
    for (variant in c("own_normal", "own_free")) {
      drawn <- ex_rate(v[[variant]][[j]], N, many)[["sum"]]
      exact <- ex_exact(v[[variant]][[j]], N)
      say(sprintf("%s ord3v, %s, item %d, %s: rate %.4f, exact %.4f", cond$model,
                  if (is.na(cond$kind)) cond$shape else cond$kind, j, variant, drawn, exact), abs(drawn - exact), 0.004)
    }
  }
  rm(many)

  # The closed form for continuous items against random cases
  for (cond in list(pick(part = "shape", type = "cont", shape = "skew157"), pick(part = "power", type = "cont"))) {
    pop   <- ex_linear(cond)
    exact <- ex_closed_form(pop)
    model <- ex_model(pop$par)
    set.seed(EX_SEED + 1L)
    N <- EX_CASES
    z <- stats::rnorm(N)
    x <- EX_SHAPES[[cond$shape]](z)
    y <- vapply(ex_items(cond), function(i) i$f(x) + sqrt(1 - i$l^2) * stats::rnorm(N), x)
    # Cases from the fitted model, for the reference
    y0 <- outer(stats::rnorm(N), pop$par$L[, 1L]) + rep(pop$par$nu, each = N) +
      matrix(stats::rnorm(length(y)), N) * rep(sqrt(diag(pop$par$Theta)), each = N)
    blocks  <- function(y) {
      lapply(split(seq_len(N), rep(1:10, length.out = N)), function(i) list(y = y[i, ], p = rep(1 / N, length(i))))
    }
    sampled <- ex_from_cases(model, blocks(y0), blocks(y))
    N_row   <- min(cond$N[[1L]])
    what    <- paste0("cont, ", cond$shape, if (!is.na(cond$kind)) paste0(", ", cond$kind), ", ")
    for (variant in c("own_normal", "own_free")) {
      here  <- exact[[variant]]
      there <- sampled[[variant]]
      # Difference of the means in standard errors of the sample; 80 values
      say(paste0(what, variant, ": means against a sample, largest z"),
          max(mapply(function(a, b) max(abs(a$mean - b$mean) / sqrt(diag(a$V) / N)), here, there)), 4.5)
      say(paste0(what, variant, ": variances against a sample, relative"),
          max(mapply(function(a, b) max(abs(diag(b$V) / diag(a$V) - 1)), here, there)), 0.05)
      # The errors of the sample move rates near .5 to .8 by about .015 (SD)
      say(paste0(what, variant, ": rates against a sample"), max(abs(rates(here, N_row) - rates(there, N_row))), 0.05)
    }
    # All sums that the two-stage variants need, and their rates
    say(paste0(what, "joint sums: correlations against a sample"), max(mapply(function(a, b) {
      s <- sqrt(diag(a$V))
      max(abs(a$V - b$V) / outer(s, s))
    }, exact$joint, sampled$joint)), 0.05)
    say(paste0(what, "two-stage variants: rates against a sample"), max(vapply(seq_along(exact$joint), function(j) {
      two <- lapply(list(exact, sampled), function(t) {
        limits <- list(own_normal = ex_limits(t$own_normal[[j]], draws), own_free = ex_limits(t$own_free[[j]], draws),
                       bins = ex_first_limits(t$joint[[j]]$tests$bins, draws))
        ex_two_stage(t$joint[[j]], N_row, joint_draws, limits)
      })
      max(abs(two[[1L]] - two[[2L]]))
    }, 0)), 0.05)
  }

  # The two steps: slopes l / sqrt(t) relative to the true ones, which should have one common factor
  for (type in c("ord3v", "ord5v")) {
    cond   <- pick(part = "shape", model = "one04", type = type, shape = "skew157")
    pop    <- ex_population(cond)
    par    <- ex_fit_ordinal(cond$model, pop$y, pop$p)
    l      <- EX_MODELS[[cond$model]]$loading
    ratio  <- function(par) par$L[, 1L] / sqrt(diag(par$Theta)) / (l / sqrt(1 - l^2))
    spread <- function(par) diff(range(ratio(par))) / mean(ratio(par))
    after  <- ex_step(ex_step(par, pop), pop)
    cat(sprintf("     %s, slopes / true slopes: %s before, %s after the steps\n", type,
                paste(sprintf("%.3f", ratio(par)), collapse = " "), paste(sprintf("%.3f", ratio(after)), collapse = " ")))
    say(paste0(type, ", skew157: relative range of the ratios after two steps (before: ", signif(spread(par), 2), ")"),
        spread(after), 0.02)
  }

  # Without a correlation the other factor says nothing. With `free` the rates can differ in the third digit: the bases of `own`
  # and `all` have other largest eigenvalues, and a combination of bins near the limit of the generalized inverse (1e-8) is kept
  # in one of them only
  cond     <- pick(part = "two", model = "two08", shape = "skew157", kind = NA)
  cond$cor <- 0
  pop      <- ex_population_two(cond)
  par      <- ex_fit_two(cond, pop)
  cat(sprintf("     estimated correlation of uncorrelated factors: %.5f\n", par$Phi[1L, 2L]))
  par$Phi[] <- diag(2L)
  v <- ex_two(par, pop)
  for (kind in c("normal", "free")) {
    say(paste0("two factors that correlate 0, ", kind, ": rates of `all` minus `own`"),
        max(abs(rates(v[[paste0("all_", kind)]]) - rates(v[[paste0("own_", kind)]])), na.rm = TRUE), if (kind == "free") 0.005 else 0.001)
  }
}

# Run ---------------------------------------------------------------------------------

# Not when the file is sourced, as the workers do
if (sys.nframe() == 0L) {
  start <- proc.time()[["elapsed"]]
  if (identical(commandArgs(trailingOnly = TRUE), "check")) {
    fc_load(package = TRUE)
    ex_check()
  } else {
    cond <- ex_conditions()
    cl   <- fc_cluster(EX_WORKERS, package = TRUE)
    invisible(parallel::clusterCall(cl, sys.source, file.path(EX_DIR, "expected.R"), envir = globalenv()))
    tab <- tryCatch(parallel::parLapplyLB(cl, split(cond, seq_len(nrow(cond))), function(k) ex_rows(k), chunk.size = 1L),
                    finally = parallel::stopCluster(cl))
    tab <- do.call(rbind, tab)
    con <- file(file.path(Sys.getenv("SIM_ROOT", EX_DIR), "expected.csv"), "wb")
    utils::write.csv(tab, con, row.names = FALSE, quote = FALSE, na = "")
    close(con)
    cat(nrow(cond), "populations,", nrow(tab), "rows,", sum(is.na(tab$sum)), "of them without a rate\n")
  }
  cat(sprintf("%.0f seconds\n", proc.time()[["elapsed"]] - start))
}
