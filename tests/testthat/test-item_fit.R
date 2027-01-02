# item_fit(): the tests "sum" and "max", whose p-values need no second fit. The test with Q1 is tested in
# test-item_fit_q1.R. The values were also compared with the code of the simulation study,
# dev/simulations/item-fit-confirm/quick.R, when the function was written.

.if_cache <- new.env()
if_get <- function(nm, make) {
  if (is.null(.if_cache[[nm]])) .if_cache[[nm]] <- make()
  .if_cache[[nm]]
}
if_fit <- function(nm) {
  if_get(nm, function() switch(
    nm,
    cont  = .fit_hs_cont("visual =~ x1 + x2 + x3", meanstructure = TRUE),
    three = .fit_hs_cont(meanstructure = TRUE)
  ))
}
if_res <- function() if_get("res", function() item_fit(if_fit("three"), seed = 1))

# Share of the interval of every node in each of `n` bins with equal probability, one at a time
if_shares <- function(x, n) {
  h     <- x[2] - x[1]
  limit <- stats::qnorm((0:n) / n)
  out   <- matrix(0, length(x), n)
  for (q in seq_along(x)) for (b in seq_len(n)) {
    from <- if (q == 1) -Inf else x[q] - h / 2
    to   <- if (q == length(x)) Inf else x[q] + h / 2
    both <- c(max(from, limit[b]), min(to, limit[b + 1]))
    if (is.finite(from) && is.finite(to)) {
      out[q, b] <- max(0, diff(both)) / h
    } else {
      out[q, b] <- as.numeric(b == if (q == 1) 1 else n)
    }
  }
  out
}

# One item in one group by a plain loop over cases: `density(i, j)` and `mean(j)` are P(y_ij | x) and E(y_j | x) at the
# nodes x, `value` the answers of the item j on their scale
if_hand <- function(value, density, mean, j, n_items, x) {
  phi <- stats::dnorm(x) / sum(stats::dnorm(x))
  sum_w <- sum_r <- rep(0, length(x))
  for (i in seq_along(value)) {
    w <- phi
    for (k in seq_len(n_items)) w <- w * density(i, k)
    w <- w / sum(w)
    if (is.na(value[i])) next
    sum_w <- sum_w + w
    sum_r <- sum_r + w * (value[i] - mean(j))
  }
  s <- if_shares(x, 20)
  n <- colSums(sum_w * s)
  # n: cases per bin given their answers; model: share of the cases per bin and sum of the means under the model
  list(rmsd = sqrt(sum(phi * (sum_r / sum_w)^2)), n = n, model = colSums(phi * s), model_sum = colSums(phi * mean(j) * s),
       D10 = colSums(sum_r * if_shares(x, 10)), phi = phi)
}

# Row of the table of bins `b` of an item for each of the 20 bins before joining
if_joined <- function(b) findInterval(stats::qnorm((1:20 - 0.5) / 20), b$from)
if_sum    <- function(x, b) as.vector(tapply(x, if_joined(b), sum))

# One factor with ordinal items: `tau`, list of thresholds of the items with the loadings `l` at the factor values x
if_ordinal <- function(x, l, tau) {
  e <- matrix(stats::rnorm(length(x) * length(l)), length(x)) * rep(sqrt(1 - l^2), each = length(x))
  y <- outer(x, l) + e
  for (j in seq_along(l)) y[, j] <- findInterval(y[, j], tau[[j]]) + 1
  colnames(y) <- paste0("y", seq_along(l))
  lavaan::cfa(paste("f =~", paste(colnames(y), collapse = " + ")), as.data.frame(y), ordered = colnames(y))
}

test_that("statistic and RMSD equal a plain loop over the cases (continuous items)", {
  fit <- if_fit("cont")
  res <- item_fit(fit, seed = 1)
  est <- lavaan::lavInspect(fit, "est")
  y   <- lavaan::lavInspect(fit, "data")
  x   <- (-60:60) / 10
  l   <- est$lambda[, 1] * sqrt(est$psi[1, 1])
  mu  <- function(j) est$nu[j, 1] + l[j] * x
  # With ML and complete data the sum of the scores is 0, so the projection changes nothing
  for (j in 1:3) {
    hand <- if_hand(y[, j], function(i, k) stats::dnorm(y[i, k], mu(k), sqrt(est$theta[k, k])), mu, j, 3, x)
    v    <- nrow(y) * colSums(hand$phi * if_shares(x, 10)) * est$theta[j, j]
    expect_equal(res$rmsd[j], hand$rmsd)
    expect_equal(res$statistic[j], sum(hand$D10^2 / v), tolerance = 1e-4)
    bins <- attr(res, "lavdiag_item_fit_bins")$observed
    bins <- bins[bins$item == res$item[j], ]
    expect_identical(bins$bin, 1:20)
    expect_equal(c(bins$from, Inf), stats::qnorm(0:20 / 20))
    expect_equal(c(-Inf, bins$to), stats::qnorm(0:20 / 20))
    expect_equal(bins$n, hand$n)
    expect_equal(bins$expected, hand$model_sum / hand$model)
  }
  expect_named(res, c(".gid", ".group", "item", "n", "n_bins", "rmsd", "test", "statistic", "p_value", "p_adjusted"))
  expect_identical(res$item, c("x1", "x2", "x3"))
  expect_identical(res$.group, rep(NA_character_, 3))
  expect_identical(res$n_bins, rep(10L, 3))
  expect_identical(res$test, rep("sum", 3))
})

test_that("the scores are the derivatives of the log-likelihood of a case", {
  tau <- c(-0.5, 0.8)
  par <- list(L = matrix(c(1.2, 0.9, -0.6), 3, 1, dimnames = list(c("a", "b", "c"), "f")), nu = c(2, 0, -1),
              Theta = diag(c(0.7, 0.5, 1.1)), tau = list(a = NULL, b = tau, c = NULL), ord = c(FALSE, TRUE, FALSE),
              alpha = 0, Phi = matrix(1))
  y <- rbind(c(3.1, 3, -2), c(0.2, 1, NA), c(NA, 2, 0.4), c(1, NA, -1))
  model <- .item_fit_one_factor(par, 1L, 1:3, list(b = c(1, 2, 3)))
  x <- model$x
  # Intercept, loading and residual variance of a; thresholds and loading of b; c as a
  p0 <- c(2, 1.2, 0.7, tau, 0.9, -1, -0.6, 1.1)
  loglik <- function(p, y) {
    d <- stats::dnorm(x)
    if (!is.na(y[1])) d <- d * stats::dnorm(y[1], p[1] + p[2] * x, sqrt(p[3]))
    if (!is.na(y[2])) {
      limits <- c(-Inf, p[4:5], Inf)
      d <- d * (stats::pnorm((limits[y[2] + 1] - p[6] * x) / sqrt(0.5)) -
                  stats::pnorm((limits[y[2]] - p[6] * x) / sqrt(0.5)))
    }
    if (!is.na(y[3])) d <- d * stats::dnorm(y[3], p[7] + p[8] * x, sqrt(p[9]))
    log(sum(d))
  }
  h <- 1e-5
  numerical <- t(apply(y, 1, function(y_i) vapply(1:9, function(k) {
    e <- replace(rep(0, 9), k, h)
    (loglik(p0 + e, y_i) - loglik(p0 - e, y_i)) / (2 * h)
  }, 0)))
  scores <- .item_fit_contributions(model, y, .item_fit_posterior(model, y))$scores
  expect_equal(scores, numerical, tolerance = 1e-7)
})

test_that("mixed items, two groups and missing values: what does not depend on simulated cases", {
  skip_on_cran()
  d <- .hs_ord(first = 0L, ordinal = c("x1", "x2"))           # coded 0, 1, 2
  d$x1[1:30] <- d$x3[21:60] <- d$x2[200:230] <- d$x3[290:301] <- NA
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3", d, ordered = c("x1", "x2"), group = "school", missing = "pairwise",
                     parameterization = "theta", group.equal = c("loadings", "thresholds"))
  res <- item_fit(fit, seed = 1, p_adjust = "bonferroni")
  expect_identical(res$.gid, rep(1:2, each = 3))
  expect_identical(res$.group, rep(c("Pasteur", "Grant-White"), each = 3))
  expect_identical(res$n, as.vector(vapply(lavaan::lavInspect(fit, "data"), function(y) colSums(!is.na(y)), numeric(3))) |>
                     as.integer())
  expect_equal(res$p_adjusted, pmin(1, 3 * res$p_value))         # 3 items, not 6

  # Group 2, whose latent variable has another mean and variance than 0 and 1
  est <- lavaan::lavInspect(fit, "est")[[2]]
  y   <- lavaan::lavInspect(fit, "data")[[2]]
  x   <- (-60:60) / 10
  eta <- est$alpha[1, 1] + sqrt(est$psi[1, 1]) * x
  prob <- function(j, k) {
    limits <- c(-Inf, est$tau[paste0(j, "|t", 1:2), 1], Inf)
    z <- function(k) (limits[k] - est$nu[j, 1] - est$lambda[j, 1] * eta) / sqrt(est$theta[j, j])
    stats::pnorm(z(k + 1)) - stats::pnorm(z(k))
  }
  items <- c("x1", "x2", "x3")
  mu <- function(j) {
    if (j == 3) est$nu["x3", 1] + est$lambda["x3", 1] * eta else prob(items[j], 2) + 2 * prob(items[j], 3)
  }
  density <- function(i, k) {
    if (is.na(y[i, k])) return(1)
    if (k == 3) stats::dnorm(y[i, 3], mu(3), sqrt(est$theta["x3", "x3"])) else prob(items[k], y[i, k])
  }
  bins <- attr(res, "lavdiag_item_fit_bins")$observed
  for (j in c(1, 3)) {
    hand <- if_hand(if (j == 1) y[, 1] - 1 else y[, 3], density, mu, j, 3, x)
    expect_equal(res$rmsd[3 + j], hand$rmsd)
    b <- bins[bins$.gid == 2 & bins$item == items[j], ]
    expect_equal(b$n, if_sum(hand$n, b))
    expect_equal(b$expected, if_sum(hand$model_sum, b) / if_sum(hand$model, b))
  }
})

test_that("the projection equals a regression of the simulated contributions on the scores", {
  skip_on_cran()
  fit  <- .fit_hs_ord("visual =~ x1 + x2 + x3")                 # WLSMV: the sum of the scores is not 0
  res  <- item_fit(fit, seed = 1)
  info <- model_info(fit)
  data <- .item_fit_data(fit, info)
  par  <- .item_fit_params(fit, info, data)
  # The simulated cases are the first random numbers that item_fit() uses
  y     <- data[[1]]
  y_sim <- withr::with_seed(1, .item_fit_simulate(par, list(y[rep(1:301, 67), ])))[[1]]
  model <- .item_fit_one_factor(par[[1]], 1L, 1:3, .ordinal_scores(fit, info))
  contributions <- function(y) .item_fit_contributions(model, y, .item_fit_posterior(model, y))
  obs <- contributions(y)
  sim <- contributions(y_sim)
  project <- function(d_sim, d_obs) {
    r <- stats::lm.fit(sim$scores, d_sim)
    list(sum = drop(colSums(d_obs) - colSums(obs$scores) %*% r$coefficients),
         sd = sqrt(colSums(as.matrix(r$residuals)^2) / 67))
  }
  bins <- attr(res, "lavdiag_item_fit_bins")$observed
  for (j in 1:3) {
    b    <- bins[bins$item == res$item[j], ]
    join <- outer(if_joined(b), b$bin, "==")
    p    <- project(sim$resid[[j]] %*% join, obs$resid[[j]] %*% join)
    # Sums of the bins, divided by the number of cases, or by half of the expected number if there are fewer
    cases <- pmax(b$n, 301 * if_sum(colSums(model$phi * model$share), b) / 2)
    expect_equal(b$resid * cases, p$sum)
    expect_equal(b$se * cases, p$sd)
  }
  p <- project(sim$skew, obs$skew)
  s <- attr(res, "lavdiag_item_fit_skewness")
  expect_equal(s$chisq, (p$sum / p$sd)^2)
  expect_equal(s$skewness, sqrt(6) * p$sum / p$sd^2)
  expect_equal(s$p_value, stats::pchisq(s$chisq, 1, lower.tail = FALSE))
})

test_that("bins with few rare answers are joined", {
  expect_identical(.item_fit_join(c(4, 0.3, 2, 0.9, 0.2, 6), 1), c(1, 2, 2, 3, 3, 4) |> as.integer())
  expect_identical(.item_fit_join(c(0.1, 0.1, 0.2), 1), rep(1L, 3))
  expect_identical(.item_fit_join(rep(Inf, 4), 20), 1:4)                 # continuous items
  # Three rare answers per bin are enough with 20 simulated cases per observed one, but not with four (N = 5000)
  d     <- list(sim = matrix(1, 2, 20), sum = rep(1, 20))
  about <- list(rare = rep(3, 20), var = rep(1, 20))
  bins  <- function(copies) vapply(.item_fit_residuals(d, about, copies)[c("sum", "max")], function(x) ncol(x$join), 1L)
  expect_identical(bins(20), c(sum = 10L, max = 20L))
  expect_identical(bins(4), c(sum = 10L, max = 10L))
})

test_that("steep items of a correct model are not flagged where the model is almost certain of the answer", {
  skip_on_cran()
  # Without joined bins, "max" flags at least one item after the correction in nearly all such datasets
  fit <- withr::with_seed(1, if_ordinal(stats::rnorm(400), rep(0.9, 10), as.list(seq(-1.5, 1.5, length.out = 10))))
  res <- item_fit(fit, test = "max", seed = 1)
  expect_true(all(res$p_adjusted > 0.05))
  expect_true(all(res$n_bins >= 3 & res$n_bins < 20))
  b <- attr(res, "lavdiag_item_fit_bins")$observed
  b <- b[b$item == "y1", ]
  expect_identical(nrow(b), res$n_bins[1])
  expect_identical(b$from, c(-Inf, b$to[-nrow(b)]))
})

test_that("an item that nearly all cases answer alike gives NA, with a warning", {
  skip_on_cran()
  fit <- withr::with_seed(1, if_ordinal(stats::rnorm(400), c(0.5, 0.7, 0.8, 0.6, 0.7), list(2.6, 0, 0.5, -0.5, 0)))
  for (test in c("sum", "max")) {
    expect_warning(res <- item_fit(fit, test = test, seed = 1), "same answer.*\\(NA\\): y1\\.")
    expect_identical(is.na(res$p_value), c(TRUE, rep(FALSE, 4)))
    expect_identical(is.na(res$statistic), is.na(res$p_value))
    expect_lt(res$n_bins[1], 3)
    expect_true(all(is.finite(res$rmsd)))
    expect_equal(res$p_adjusted[-1], stats::p.adjust(res$p_value[-1], "holm"))
  }
  expect_warning(p <- item_fit_plot(res), "could not test them: y1\\.")
  expect_setequal(p$data$item, paste0("y", 2:5))
})

test_that("three items with two categories have one thing left to test, so their p-values are alike", {
  skip_on_cran()
  fit <- withr::with_seed(4, {
    x <- stats::rnorm(600)
    if_ordinal(x + 0.3 * (x^2 - 1), c(0.7, 0.6, 0.8), list(0, 0.2, -0.2))
  })
  res <- suppressWarnings(item_fit(fit, seed = 1))
  expect_lt(diff(range(res$p_value)), 0.03)
  expect_lt(max(res$p_value), 0.5)                                       # not alike only because nothing deviates
})

test_that("a curved item is flagged and the others are not, by both tests", {
  skip_on_cran()
  d <- withr::with_seed(1, {
    x <- stats::rnorm(500)
    y <- outer(x, c(0.7, 0.6, 0.8, 0.7, 0.6)) + matrix(stats::rnorm(2500, sd = 0.7), 500)
    y[, 2] <- y[, 2] + 0.3 * (x^2 - 1)
    stats::setNames(as.data.frame(y), paste0("y", 1:5))
  })
  fit <- lavaan::cfa("f =~ y1 + y2 + y3 + y4 + y5", d, meanstructure = TRUE)
  for (test in c("sum", "max")) {
    res <- suppressWarnings(item_fit(fit, test = test, seed = 1))    # the test of the skewness may react, too
    expect_identical(res$test, rep(test, 5))
    expect_identical(res$p_adjusted < 0.05, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  }
})

test_that("models that the new tests cannot handle get Q1, with a message", {
  skip_on_cran()
  run <- function(model) {
    item_fit(.fit_hs_cont(model, meanstructure = TRUE), n_sim = 1, n_draws = 1, seed = 1, plan = "sequential")
  }
  one <- "visual =~ x1 + x2 + x3 + x4"
  expect_message(res <- run(paste(one, "\n textual =~ x4 + x5 + x6")), "exactly one latent variable: x4\\.")
  expect_identical(unique(res$test), "q1")
  expect_message(run(paste(one, "\n x1 ~~ x3")), "correlated residuals.*: x1 and x3\\.")
  expect_message(run(paste(one, "\n speed =~ x8 + x9")), "fewer than three items: speed\\.")

  # No reason for Q1: a residual covariance between items of different latent variables, a second-order factor
  expect_no_message(res <- run(paste(.model_hs_ord, "\n g =~ visual + textual + speed\n x1 ~~ x4")))
  expect_identical(unique(res$test), "sum")
  expect_identical(attr(res, "lavdiag_item_fit_skewness")$lv, c("visual", "textual", "speed"))
})

test_that("the reference of \"sum\" depends on the size of the group", {
  skip_on_cran()
  d <- withr::with_seed(1, {
    y <- outer(stats::rnorm(801), c(0.7, 0.6, 0.8)) + matrix(stats::rnorm(3 * 801, sd = 0.7), 801)
    data.frame(y, g = rep(c("small", "large"), c(300, 501)))
  })
  fit <- lavaan::cfa("f =~ X1 + X2 + X3", d, group = "g", meanstructure = TRUE)
  res <- item_fit(fit, seed = 1)
  # Sums of drawn cases up to 500 cases, normal draws above
  expect_identical(attr(res, "lavdiag_item_fit_meta")[c("n_cases", "n_ref")], list(n_cases = c(20100L, 20040L), n_ref = c(1999L, 9999L)))
  expect_identical(dim(attr(res, "lavdiag_item_fit_bins")$largest), c(1999L, 6L))
  p <- res$p_value * rep(c(2000, 10000), each = 3)
  expect_equal(p, round(p))
  expect_identical(attr(item_fit(fit, test = "max", seed = 1), "lavdiag_item_fit_meta")$n_ref, c(1999L, 1999L))
})

test_that("a skewed latent variable gives a warning with its skewness, a normal one does not", {
  skip_on_cran()
  make <- function(x) {
    y <- outer(x, c(0.7, 0.6, 0.8, 0.7)) + matrix(stats::rnorm(4000, sd = 0.7), 1000)
    lavaan::cfa("f =~ V1 + V2 + V3 + V4", as.data.frame(y), meanstructure = TRUE)
  }
  skewed <- withr::with_seed(1, make((stats::rchisq(1000, 8) - 8) / 4))          # skewness 1
  expect_warning(res <- item_fit(skewed, seed = 1), "skewed distribution of f \\(estimated skewness [01]\\.")
  s <- attr(res, "lavdiag_item_fit_skewness")
  expect_named(s, c(".gid", ".group", "lv", "skewness", "chisq", "p_value", "p_adjusted"))
  expect_lt(abs(s$skewness - 1), 0.25)
  expect_no_warning(item_fit(withr::with_seed(1, make(stats::rnorm(1000))), seed = 1))
})

test_that("an item without residual variance gives NA for its latent variable, with a warning", {
  skip_on_cran()
  fit <- .fit_hs_cont("visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6\n x5 ~~ 0.0001 * x5", meanstructure = TRUE)
  expect_warning(res <- item_fit(fit, seed = 1), "not tested \\(NA\\): x5 of textual")
  for (column in c("statistic", "p_value", "p_adjusted")) {
    expect_identical(is.na(res[[column]]), rep(c(FALSE, TRUE), each = 3))
  }
  expect_true(all(is.finite(res$rmsd)))
  expect_equal(res$p_adjusted[1:3], stats::p.adjust(res$p_value[1:3], "holm"))
  expect_warning(p <- item_fit_plot(res), "could not test them: x4, x5, x6")
  expect_identical(unique(p$data$item), c("x1", "x2", "x3"))
  expect_error(item_fit_plot(res, items = "x5"), "nothing to plot")
})

test_that("a seed gives the same result and keeps the session's RNG", {
  skip_on_cran()
  set.seed(42)
  before <- .Random.seed
  res <- if_res()
  expect_identical(item_fit(if_fit("three"), seed = 1), res)
  expect_identical(.Random.seed, before)
  expect_false(identical(item_fit(if_fit("three"), seed = 2)$p_value, res$p_value))
  meta <- attr(res, "lavdiag_item_fit_meta")
  expect_identical(meta, list(test = "sum", p_adjust = "holm", seed = 1, n_cases = 301L * 67L, n_ref = 1999L))
})

test_that("arguments and unsupported models give clear errors", {
  fit <- if_fit("cont")
  expect_error(item_fit(fit, test = "q1"), "arg")
  expect_error(item_fit(fit, n_bins = 1), "n_bins")
  expect_error(item_fit(fit, n_sim = 0), "n_sim")
  expect_error(item_fit(fit, n_draws = 1.5), "n_draws")
  expect_error(item_fit(fit, seed = "a"), "seed")
  expect_error(item_fit(fit, p_adjust = "none of these"), "arg")
  expect_error(item_fit(fit, plan = "cluster"), "cluster")

  d <- lavaan::HolzingerSwineford1939
  m <- "visual =~ x1 + x2 + x3"
  expect_error(item_fit(lavaan::cfa(m, d)), "meanstructure")
  expect_error(item_fit(lavaan::cfa(paste(m, "\n visual ~ ageyr"), d, meanstructure = TRUE)),
               "item_fit\\(\\) does not support models with exogenous observed covariates")
  d$w <- rep(1:7 / 4, 43)
  expect_error(item_fit(lavaan::cfa(m, d, sampling.weights = "w", meanstructure = TRUE)), "weights")
  fit_cl <- suppressWarnings(lavaan::cfa(m, d, cluster = "w", meanstructure = TRUE))   # few clusters
  expect_error(item_fit(fit_cl), "cluster")
  # The table of a sam() fit holds its estimates: a refit would return them for any data
  expect_error(item_fit(lavaan::sam(m, d, meanstructure = TRUE)), "sam")

  # Correlations .6, .6 and .3 need a squared loading of .6 * .6 / .3 = 1.2, i.e. a negative
  # residual variance of y1
  r <- matrix(c(1, .6, .6, .6, 1, .3, .6, .3, 1), 3)
  y <- withr::with_seed(1, matrix(stats::rnorm(900), 300) %*% chol(r))
  colnames(y) <- c("y1", "y2", "y3")
  fit <- suppressWarnings(lavaan::cfa("f =~ y1 + y2 + y3", as.data.frame(y), meanstructure = TRUE))
  expect_error(item_fit(fit), "not admissible")
  # A residual variance fixed at 0 passes lavaan's check, but leaves no plausible values
  fit <- lavaan::cfa(paste(m, "\n f =~ 1 * x4\n x4 ~~ 0 * x4"), d, meanstructure = TRUE)
  expect_error(item_fit(fit), "x4 \\(0\\).* item_fit\\(\\) needs a proper model")
})
