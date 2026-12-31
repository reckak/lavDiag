# person_fit(): the distance of every person from the model (.person_fit_distance()), compared
# with lavaan::lavPredict(type = "resid", method = "ML", mdist = TRUE) and with values computed
# without the shortcuts of the package.

# Parameters and data of every group of a fit
pf_groups <- function(fit) {
  info <- model_info(fit)
  data <- .item_fit_data(fit, info)
  Map(function(y, par) list(y = y, par = par), data, .item_fit_params(fit, info, data))
}
pf_distance <- function(y, par) .person_fit_distance(y, .person_fit_model(par))

# lavaan's distances, one vector per group
pf_lavaan <- function(fit, ...) {
  res <- lavaan::lavPredict(fit, type = "resid", method = "ML", mdist = TRUE, ...)
  lapply(attr(res, "mdist"), as.numeric)
}

# The formula of the distance for one person with continuous indicators, from the answered items and
# the factors `lv`, which must all have answered items
pf_formula <- function(y, par, lv) {
  o  <- !is.na(y)
  L  <- par$L[o, lv, drop = FALSE]
  Ti <- solve(par$Theta[o, o])
  M  <- Ti - Ti %*% L %*% solve(t(L) %*% Ti %*% L, t(L) %*% Ti)
  e  <- y[o] - par$nu[o]
  drop(t(e) %*% M %*% e)
}

# A model written down by hand: one factor for `length(load)` items with four categories, the
# items `cont` continuous
pf_one_factor <- function(load, cont = integer()) {
  p   <- length(load)
  tau <- rep(list(c(-0.8, 0.1, 1.2)), p)
  tau[cont] <- list(NULL)
  list(L = matrix(load, dimnames = list(NULL, "f")), nu = seq(-0.3, 0.3, length.out = p),
       Theta = diag(seq(0.4, 0.9, length.out = p)), tau = tau, ord = !(seq_len(p) %in% cont),
       alpha = 0.2, Phi = matrix(1.3))
}

# Persons drawn from the model
pf_simulate <- function(par, n) {
  eta <- matrix(stats::rnorm(n * ncol(par$L)), n) %*% chol(par$Phi) + rep(par$alpha, each = n)
  eps <- matrix(stats::rnorm(n * nrow(par$L)), n) %*% chol(par$Theta)
  y   <- eta %*% t(par$L) + eps + rep(par$nu, each = n)
  for (j in which(par$ord)) y[, j] <- findInterval(y[, j], par$tau[[j]], left.open = TRUE) + 1
  unname(y)
}

# Distance and score of one person in a model with one factor and independent errors, by a sum
# over a fine grid for the factor. With e = y* - nu - Lambda eta, d2 is the mean over the posterior
# of E(e' M e | eta, answers).
pf_grid <- function(y, par, eta = seq(-12, 12, length.out = 2001)) {
  th <- diag(par$Theta)
  M  <- diag(1 / th) - tcrossprod(par$L / th) / sum(par$L^2 / th)
  log_post <- stats::dnorm(eta, par$alpha, sqrt(par$Phi[1]), log = TRUE)
  m <- v <- matrix(0, length(eta), length(y))
  for (j in seq_along(y)) {
    mu <- par$nu[j] + par$L[j] * eta
    s  <- sqrt(th[j])
    if (is.na(y[j])) {
      v[, j] <- th[j]
    } else if (!par$ord[j]) {
      m[, j]   <- y[j] - mu
      log_post <- log_post + stats::dnorm(y[j], mu, s, log = TRUE)
    } else {
      cuts <- c(-Inf, par$tau[[j]], Inf)
      a <- (cuts[y[j]] - mu) / s
      b <- (cuts[y[j] + 1] - mu) / s
      P <- ifelse(a > 0, stats::pnorm(-a) - stats::pnorm(-b), stats::pnorm(b) - stats::pnorm(a))
      h <- (stats::dnorm(a) - stats::dnorm(b)) / P
      x <- function(z) ifelse(is.finite(z), z, 0) * stats::dnorm(z)
      m[, j]   <- s * h
      v[, j]   <- s^2 * (1 + (x(a) - x(b)) / P - h^2)
      log_post <- log_post + log(P)
    }
  }
  ok <- is.finite(log_post)                 # P underflows far away from the posterior
  w  <- exp(log_post[ok] - max(log_post[ok]))
  w  <- w / sum(w)
  m  <- m[ok, ]
  c(d2    = sum(w * (rowSums((m %*% M) * m) + drop(v[ok, ] %*% diag(M)))),
    score = sum(w * eta[ok]) - par$alpha)
}

# Continuous indicators -----------------------------------------------------------

test_that("distances with continuous indicators equal those of lavaan (groups, missing values)", {
  model <- "visual =~ x1 + x2 + x3 + x9\n textual =~ x4 + x5 + x6\n speed =~ x7 + x8 + x9\n x1 ~~ x4"
  fit   <- .fit_hs_cont(model, group = "school", missing = "ml", n_miss = 30)
  lav   <- pf_lavaan(fit)
  lv    <- c("visual", "textual", "speed")
  for (g in 1:2) {
    group <- pf_groups(fit)[[g]]
    y     <- group$y
    seen  <- !is.na(y)
    res   <- pf_distance(y, group$par)
    # Everybody here has an answered item of every factor (lavaan returns 0 without one)
    expect_true(all(seen %*% (group$par$L[, lv] != 0) > 0))
    expect_equal(res$df, rowSums(seen) - 3)
    # With one of the items x1 and x4, whose errors are correlated, missing, lavaan 0.7-4 uses the
    # block of the inverse of Theta instead of the inverse of the block
    one <- seen[, "x1"] != seen[, "x4"]
    expect_true(any(one) && any(!seen[!one, ]))
    expect_equal(res$d2[!one], lav[[g]][!one], tolerance = 1e-6)
    expect_equal(res$d2[one], apply(y[one, ], 1, pf_formula, par = group$par, lv = lv),
                 tolerance = 1e-8)
  }
  expect_null(res$scores)

  # Persons who did not answer the items of all factors: none of speed (nor x9 of visual), all but
  # one item, all items
  y   <- y[rowSums(is.na(y)) == 0, ][1:3, ]
  y[1, c("x7", "x8", "x9")] <- NA
  y[2, colnames(y) != "x5"] <- NA
  y[3, ] <- NA
  res <- pf_distance(y, group$par)
  expect_equal(res$df, c(4, 0, 0))
  expect_equal(res$d2, c(pf_formula(y[1, ], group$par, lv[1:2]), NA, NA), tolerance = 1e-8)
})

test_that("a second-order factor does not count as a factor of the items", {
  skip_on_cran()
  # not compared with lavaan 0.7-4, which subtracts the empty column of Lambda from the df
  fit   <- .fit_hs_cont(paste(.model_hs_ord, "\n g =~ visual + textual + speed"),
                        meanstructure = TRUE)
  group <- pf_groups(fit)[[1]]
  res   <- pf_distance(group$y, group$par)
  exact <- apply(group$y, 1, pf_formula, par = group$par, lv = c("visual", "textual", "speed"))
  expect_equal(res$d2, exact, tolerance = 1e-8)
  expect_identical(unique(res$df), 6L)
  ext   <- .person_fit_extreme(group$y, .person_fit_model(group$par))
  total <- stats::mahalanobis(group$y, colMeans(group$y), lavaan::fitted(fit)$cov)
  expect_equal(ext$d2, unname(total) - exact, tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(colnames(ext$scores), c("visual", "textual", "speed"))
})

# Ordinal and mixed indicators ----------------------------------------------------

test_that("distances and scores equal the integral over one ordinal factor", {
  par <- pf_one_factor(c(0.5, 0.8, -0.7, 1.1, 0.9, 0.6))
  y   <- rbind(withr::with_seed(1, pf_simulate(par, 20)), 1, 4, c(1, 4, 1, 4, 1, 4))
  y[1, 1:3] <- NA
  y[2, 6]   <- NA
  res   <- pf_distance(y, par)
  exact <- t(apply(y, 1, pf_grid, par = par))
  # the entries of the tables are 0.01 SD of the error apart
  expect_lt(max(abs(res$d2 - exact[, "d2"])), 0.02)
  expect_lt(max(abs(res$scores[, "f"] - exact[, "score"])), 0.005)
  expect_identical(unique(res$df), 5L)
})

test_that("an extreme continuous value, outside the tables, is computed exactly", {
  par <- pf_one_factor(c(0.8, 0.7, 0.9, 1.2), cont = 4)
  # the factor is about 10 for the first and -20 for the second person; the tables end at 7 to 8
  y     <- rbind(c(2, 4, 1, 40), c(3, NA, 1, -60), c(2, 3, 1, 1))
  res   <- pf_distance(y, par)
  exact <- t(apply(y, 1, pf_grid, par = par, eta = seq(-40, 40, length.out = 8001)))
  expect_lt(max(abs(res$d2 - exact[, "d2"])), 0.02)
  expect_lt(max(abs(res$scores[, "f"] - exact[, "score"])), 0.005)
})

test_that("distances of ordinal and mixed models equal those of lavaan", {
  skip_on_cran()
  # lavaan averages over random draws. With 20,000 draws, the SD of its error is about 0.02 here
  # (from two runs with different seeds; the largest difference between them was 0.07).
  expect_lavaan <- function(fit, group, data, rows) {
    lav <- withr::with_seed(1, pf_lavaan(fit, newdata = data[rows, ], mdist_draws = 20000))[[1]]
    res <- pf_distance(group$y[rows, ], group$par)
    expect_lt(max(abs(res$d2 - lav)), 0.1)
  }
  # two factors, a cross-loading and a correlated error
  model <- "f1 =~ x1 + x2 + x3 + x9\n f2 =~ x7 + x8 + x9\n x1 ~~ x7"
  delta <- .fit_hs_ord(model)
  group <- pf_groups(delta)[[1]]
  expect_lavaan(delta, group, .hs_ord(), 1:25)
  # the scores against the numerical integration of lavaan, which is exact to 0.001
  eap <- lavaan::lavPredict(delta, newdata = .hs_ord()[1:25, ], method = "EAP")
  expect_lt(max(abs(pf_distance(group$y[1:25, ], group$par)$scores - eap)), 0.05)

  # the same model in the other parameterization
  theta <- pf_groups(.fit_hs_ord(model, parameterization = "theta"))[[1]]
  expect_equal(pf_distance(group$y, group$par)$d2, pf_distance(theta$y, theta$par)$d2,
               tolerance = 1e-3)

  # mixed items, a correlated error of an ordinal and a continuous item, missing answers
  mixed <- .fit_mixed_rescov()
  data  <- .make_mixed_rescov_data()
  expect_lavaan(mixed, pf_groups(mixed)[[1]], data, which(rowSums(is.na(data)) > 0)[1:25])
})

test_that("simulated persons have the mean df, and equal answers have identical values", {
  skip_on_cran()
  par <- pf_groups(.fit_hs_ord("f1 =~ x1 + x2 + x3 + x9\n f2 =~ x7 + x8 + x9\n x1 ~~ x7"))[[1]]$par
  y   <- withr::with_seed(1, pf_simulate(par, 5000))
  res <- pf_distance(y, par)
  expect_lt(abs(mean(res$d2) - 4), 4 * stats::sd(res$d2) / sqrt(5000))

  # one value for every pattern of answers
  first <- match(do.call(paste, as.data.frame(y)), do.call(paste, as.data.frame(unique(y))))
  expect_gt(sum(duplicated(first)), 1000)
  expect_identical(res$d2, res$d2[!duplicated(first)][first])
  # other persons, another order and other chunks: the same up to rounding
  some <- c(4000:3001, 7)
  few  <- pf_distance(y[some, ], par)
  expect_equal(few$d2, res$d2[some], tolerance = 1e-12)
  expect_equal(few$scores, res$scores[some, ], tolerance = 1e-10)
})

# person_fit() --------------------------------------------------------------------

.pf_cache <- new.env()
pf_fit <- function(nm) {
  if (is.null(.pf_cache[[nm]])) {
    two <- "f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6"
    .pf_cache[[nm]] <- switch(
      nm,
      cont    = .fit_hs_cont(two),
      ord     = .fit_hs_ord(two),
      # 30 missing answers per item, and a person with one answer only
      ord_na  = {
        d <- .hs_ord()
        withr::with_seed(1, for (j in paste0("x", 1:6)) d[[j]][sample.int(301, 30)] <- NA)
        d[5, paste0("x", 1:6)] <- list(NA, NA, 2L, NA, NA, NA)
        lavaan::cfa(two, d, ordered = TRUE, missing = "pairwise")
      },
      # twelve items with five categories, the first 100 of 400 persons answer at random
      careless = {
        par <- pf_one_factor(seq(0.8, 1.3, length.out = 12))
        par$tau <- lapply(rep(c(-0.7, 0, 0.7), 4), function(shift) shift + c(-1.8, -0.7, 0.7, 1.8))
        d <- withr::with_seed(1, {
          y <- pf_simulate(par, 400)
          y[1:100, ] <- sample.int(5, 1200, replace = TRUE)
          as.data.frame(y)
        })
        lavaan::cfa(paste("f =~", paste(names(d), collapse = " + ")), d, ordered = TRUE)
      }
    )
  }
  .pf_cache[[nm]]
}
# The arguments that most tests share
pf_run <- function(fit, ..., n_sim = 2000) {
  person_fit(fit, ..., n_sim = n_sim, seed = 1, plan = "sequential", verbose = FALSE)
}
pf_meta <- function(res) attr(res, "lavdiag_person_fit_meta")

# Observed and simulated persons, as person_fit() draws them, and their distances
pf_hand <- function(fit, n_sim, use = TRUE) {
  g   <- pf_groups(fit)[[1]]
  own <- g$y[use, ]
  sim <- withr::with_seed(1, {
    rows <- own[sample.int(nrow(own), n_sim, replace = TRUE), ]
    .item_fit_simulate(list(g$par), list(rows))[[1]]
  })
  y <- unname(rbind(own, sim))
  c(list(gone = is.na(y) %*% (g$par$L != 0), own = seq_len(nrow(own)), y = y, par = g$par),
    pf_distance(y, g$par))
}
pf_share <- function(z, own) vapply(z[own], function(x) mean(c(1, z[-own] >= x - 1e-9)), 0)

# How extreme the factor scores are, for one group, and the same for every row of `y` and `scores` by hand: squared
# distance of the scores from 0 with their covariance matrix for persons with the same answered items. The mean
# of the category of an ordinal item is an indicator with the share `kept` of the reliability of y*.
pf_extreme <- function(res, g = 1L) attr(res, "lavdiag_person_fit_model")$extreme[[g]]
pf_extreme_hand <- function(y, scores, par) {
  S <- par$L %*% par$Phi %*% t(par$L) + par$Theta
  for (j in which(par$ord)) {
    cuts <- c(-Inf, (par$tau[[j]] - par$nu[j] - sum(par$L[j, ] * par$alpha)) / sqrt(S[j, j]), Inf)
    P    <- diff(stats::pnorm(cuts))
    kept <- sum(P * (diff(stats::dnorm(cuts)) / P)^2)
    S[j, j] <- S[j, j] / kept
  }
  t(vapply(seq_len(nrow(y)), function(i) {
    o  <- !is.na(y[i, ])
    lv <- colSums(par$L[o, , drop = FALSE] != 0) > 0
    B  <- par$L[o, lv, drop = FALSE] %*% par$Phi[lv, lv]
    s  <- scores[i, lv]
    c(d2 = drop(s %*% solve(t(B) %*% solve(S[o, o], B), s)), df = sum(lv))
  }, numeric(2)))
}
pf_minus_log_p <- function(x) -stats::pchisq(x[, "d2"], x[, "df"], lower.tail = FALSE, log.p = TRUE)

test_that("continuous indicators: chi-square, rows of the data, NA without a degree of freedom", {
  d <- .hs_cont()
  d$g <- rep(c("b", "a"), length.out = 301)                  # the groups alternate
  d[7, paste0("x", c(2, 3, 5, 6))] <- NA
  fit <- lavaan::cfa("f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6", d, group = "g", missing = "ml")
  res <- person_fit(fit, p_adjust = "holm")

  expect_named(res, c(".rid", ".gid", ".group", "n_items", "d2", "df", "p_value", "p_adjusted"))
  expect_identical(res$.rid, 1:301)
  expect_identical(res$.group, d$g)
  expect_identical(res$n_items[6:7], c(6L, 2L))
  expect_identical(res$df[6:7], c(4L, 0L))
  expect_identical(which(is.na(res$d2)), 7L)
  for (g in 1:2) {
    x    <- pf_groups(fit)[[g]]
    hand <- pf_distance(x$y, x$par)$d2
    mine <- res[res$.gid == g, ]
    expect_equal(mine$d2, hand)
    expect_equal(mine$p_value, 1 - stats::pchisq(hand, 4))
    expect_equal(mine$p_adjusted, stats::p.adjust(mine$p_value, "holm"))
  }
  expect_identical(pf_meta(res)[1:4], list(reference = "chi-square", n_sim = NA_integer_,
                                           p_adjust = "holm", seed = NULL))
  expect_identical(nrow(pf_meta(res)$rounds), 0L)
})

test_that("extreme factor scores, continuous: distance of Bartlett's scores, the rest of the total distance", {
  fit  <- .fit_hs_cont()
  res  <- person_fit(fit)
  ext  <- pf_extreme(res)
  est  <- lavaan::lavInspect(fit, "est")
  bart <- lavaan::lavPredict(fit, method = "Bartlett")
  d2   <- stats::mahalanobis(bart, 0, est$psi + solve(t(est$lambda) %*% solve(est$theta, est$lambda)))
  expect_equal(ext$d2, as.numeric(d2), tolerance = 1e-6)
  y     <- lavaan::lavInspect(fit, "data")
  total <- stats::mahalanobis(y, colMeans(y), lavaan::fitted(fit)$cov)
  expect_equal(ext$d2, as.numeric(total) - res$d2, tolerance = 1e-6)
  expect_equal(unname(ext$scores), unname(unclass(lavaan::lavPredict(fit))), tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(colnames(ext$scores), c("visual", "textual", "speed"))
  expect_identical(unique(ext$df), 3L)
  expect_equal(ext$p, 1 - stats::pchisq(ext$d2, 3))
  expect_identical(c(sum(res$p_value <= 0.05), sum(ext$p <= 0.05), sum(pmax(res$p_value, ext$p) <= 0.05)),
                   c(18L, 16L, 2L))
})

test_that("extreme factor scores, continuous: missing answers, groups, factors without answers", {
  skip_on_cran()
  d <- .hs_cont(30)
  d$g <- rep(c("b", "a"), length.out = 301)
  d[c(7, 8), paste0("x", 4:6)] <- NA
  d[9, paste0("x", 2:9)] <- NA                               # one answer: not tested
  fit <- lavaan::cfa(.model_hs_ord, d, group = "g", missing = "ml")
  res <- person_fit(fit)
  for (g in 1:2) {
    x     <- pf_groups(fit)[[g]]
    ext   <- pf_extreme(res, g)
    mine  <- res[res$.gid == g, ]
    mu    <- drop(x$par$nu + x$par$L %*% x$par$alpha)
    Sigma <- x$par$L %*% x$par$Phi %*% t(x$par$L) + x$par$Theta
    total <- apply(x$y, 1, function(y) {
      o <- !is.na(y)
      stats::mahalanobis(y[o], mu[o], Sigma[o, o, drop = FALSE])
    })
    ok <- !is.na(mine$p_value)
    expect_equal(ext$d2[ok], (total - mine$d2)[ok], tolerance = 1e-6)
    expect_equal(ext$df[ok], (mine$n_items - mine$df)[ok])
    expect_equal(ext$p[ok], 1 - stats::pchisq(ext$d2[ok], ext$df[ok]))
    expect_true(all(is.na(c(ext$d2[!ok], ext$df[!ok], ext$p[!ok], ext$scores[!ok, ]))))
    expect_true(2L %in% ext$df)
  }
  expect_true(is.na(res$p_value[9]))
})

test_that("extreme factor scores, ordinal: scores from a grid, p-values from the simulated persons", {
  skip_on_cran()
  fit  <- .fit_hs_ord("f =~ x1 + x2 + x3 + x4")
  ext  <- pf_extreme(pf_run(fit))
  hand <- pf_hand(fit, 2000)
  one  <- unique(hand$y)
  at   <- match(do.call(paste, as.data.frame(hand$y)), do.call(paste, as.data.frame(one)))
  s    <- apply(one, 1, pf_grid, par = hand$par)["score", ]
  expect_lt(max(abs(ext$scores[, "f"] - s[at][hand$own])), 0.005)
  by_hand <- pf_extreme_hand(one, cbind(f = s), hand$par)
  expect_equal(ext$d2, by_hand[at, "d2"][hand$own], tolerance = 0.01)
  expect_identical(unique(ext$df), 1L)
  # The share of simulated persons whose score is at least as far from 0; two patterns with nearly the same
  # distance can change their places
  far   <- abs(s[at])
  share <- function(margin) vapply(far[hand$own], function(x) mean(c(1, far[-hand$own] >= x + margin)), 0)
  expect_true(all(ext$p >= share(0.01) & ext$p <= share(-0.01)))
  expect_lt(mean(share(-0.01) - share(0.01)), 0.05)

  # Categories that nobody reaches keep nothing: the mean of |z| is sqrt(2 / pi)
  expect_equal(.person_fit_kept(c(0, 40, 41)), 2 / pi)
  expect_equal(.person_fit_kept(c(-40, 0)), 2 / pi)
})

test_that("extreme factor scores, ordinal and mixed with missing answers: equal a computation by hand", {
  skip_on_cran()
  ext  <- pf_extreme(pf_run(pf_fit("ord_na")))
  hand <- pf_hand(pf_fit("ord_na"), 2000, use = -5)
  all  <- pf_extreme_hand(hand$y, hand$scores, hand$par)
  expect_equal(ext$scores[-5, ], hand$scores[hand$own, ])
  expect_equal(ext$d2[-5], all[hand$own, "d2"])
  expect_equal(ext$df[-5], all[hand$own, "df"])
  expect_equal(ext$p[-5], pf_share(pf_minus_log_p(all), hand$own))
  expect_true(all(is.na(c(ext$d2[5], ext$df[5], ext$p[5], ext$scores[5, ]))))

  # Correlated errors of an ordinal and a continuous item
  ext  <- pf_extreme(pf_run(.fit_mixed_rescov()))
  g    <- pf_groups(.fit_mixed_rescov())[[1]]
  some <- c(which(rowSums(is.na(g$y)) > 0)[1:10], which(rowSums(is.na(g$y)) == 0)[1:10])
  expect_equal(ext$d2[some], pf_extreme_hand(g$y[some, ], ext$scores[some, , drop = FALSE], g$par)[, "d2"])
})

test_that("with known parameters, 5% of the persons have extreme scores, also with missing answers", {
  skip_on_cran()
  # 12 items: with few items and categories there are few different scores, and the shares are less exact
  ord     <- pf_one_factor(seq(0.6, 1.1, length.out = 12))
  ord$tau <- rep(list(c(-1.8, -0.7, 0.7, 1.8)), 12)
  pars    <- list(cont = pf_groups(pf_fit("cont"))[[1]]$par, ord = ord)
  for (nm in names(pars)) {
    par <- pars[[nm]]
    y   <- withr::with_seed(1, {
      y    <- pf_simulate(par, 20000)
      gone <- matrix(stats::runif(length(y)) < 0.3, nrow(y))
      gone[1:10000, ] <- FALSE
      y[gone] <- NA
      y
    })
    test  <- .person_fit_test(list(par), list(y), if (nm == "ord") "conditional" else "chi-square", 20000, seed = 2)
    p     <- test$extreme[[1]]$p
    share <- c(complete = mean(p[1:10000] <= 0.05), missing = mean(p[-(1:10000)] <= 0.05, na.rm = TRUE))
    # The standard error of a share is .002
    expect_true(all(share > 0.04 & share < 0.06), label = paste(nm, paste(round(share, 4), collapse = " ")))
  }
})

test_that("arguments and unsupported models give clear errors", {
  fit <- pf_fit("cont")
  expect_error(person_fit(fit, n_sim = 100), "n_sim")
  expect_error(person_fit(fit, refit = NA), "refit")
  expect_error(person_fit(fit, reference = "scaled"), "arg")
  expect_error(person_fit(fit, p_adjust = "none of these"), "arg")
  expect_error(person_fit(fit, seed = "a"), "seed")
  expect_error(person_fit(fit, plan = "cluster"), "cluster")
  d <- lavaan::HolzingerSwineford1939
  m <- "visual =~ x1 + x2 + x3 + x4"
  expect_error(person_fit(lavaan::cfa(paste(m, "\n visual ~ ageyr"), d)),
               "person_fit\\(\\) does not support models with exogenous observed covariates")

  # one item per factor: no degree of freedom for anybody
  expect_error(person_fit(lavaan::cfa("a =~ x1\n b =~ x4\n x1 ~~ 0.5 * x1\n x4 ~~ 0.5 * x4", d)),
               "nobody can be tested.*degree of freedom")

  # Only estimates are needed without a refit; the means are the weighted ones, as in lavaan
  d$w <- rep(1:7 / 4, 43)
  weighted <- lavaan::cfa(m, d, sampling.weights = "w")
  expect_equal(person_fit(weighted)$d2, pf_lavaan(weighted)[[1]], tolerance = 1e-6)
  expect_error(person_fit(weighted, refit = TRUE), "person_fit\\(refit = TRUE\\).* weights")
  two_step <- lavaan::sam(m, d)
  expect_false(anyNA(person_fit(two_step)$p_value))
  expect_error(person_fit(two_step, refit = TRUE), "sam")
})

test_that("ordinal items: p-values of both references equal a computation by hand", {
  skip_on_cran()
  # All simulated persons
  hand <- pf_hand(pf_fit("ord"), 2000)
  # The warning gives the lowest and the highest share of flagged persons by scores
  sim    <- .person_fit_shares(hand$d2[-hand$own], hand$scores[-hand$own, ])
  shares <- sprintf("between %.1f%% and %.1f%% .*\"conditional\"", 100 * min(sim$share), 100 * max(sim$share))
  expect_warning(res <- pf_run(pf_fit("ord"), reference = "marginal"), shares)
  expect_equal(res$d2, hand$d2[hand$own])
  expect_equal(res$p_value, pf_share(hand$d2, hand$own))

  # Persons with similar scores
  by_scores <- function(hand, formula) {
    x <- as.data.frame(cbind(hand$scores, hand$gone))
    names(x) <- c("s1", "s2", "m1", "m2")
    for (s in c("s1", "s2")) {
      r <- range(x[-hand$own, s])
      x[hand$own, s] <- pmin(pmax(x[hand$own, s], r[1]), r[2])
    }
    x$u  <- ((hand$d2 / 4)^(1 / 3) - (1 - 2 / 36)) / sqrt(2 / 36)
    sim  <- x[-hand$own, ]
    avg  <- mgcv::bam(stats::update(formula, u ~ .), data = sim, discrete = TRUE)
    sim$sq <- stats::residuals(avg)^2 + 1e-8
    var  <- mgcv::bam(stats::update(formula, sq ~ .), data = sim, discrete = TRUE,
                      family = stats::Gamma("log"))
    z <- (x$u - stats::predict(avg, x)) / sqrt(stats::predict(var, x, type = "response"))
    pf_share(as.numeric(z), hand$own)
  }
  res <- pf_run(pf_fit("ord"))
  expect_equal(res$p_value, by_scores(hand, ~ s(s1, k = 10) + s(s2, k = 10)))
  expect_identical(pf_meta(res)[c("reference", "n_sim", "seed")],
                   list(reference = "conditional", n_sim = 2000L, seed = 1))

  # Missing answers: person 5 has no degree of freedom and is no model for simulated persons
  res  <- pf_run(pf_fit("ord_na"))
  hand <- pf_hand(pf_fit("ord_na"), 2000, use = -5)
  expect_identical(which(is.na(res$p_value)), 5L)
  expect_equal(res$d2[-5], hand$d2[hand$own])
  expect_equal(res$p_value[-5], by_scores(hand, ~ s(s1, k = 10) + s(s2, k = 10) + m1 + m2))
})

test_that("counts of missing answers that depend on each other are left out", {
  skip_on_cran()
  # a bifactor model: the count of the general factor is the sum of the others
  gone   <- cbind(c(1, 0, 2, 1, 3), c(1, 0, 1, 0, 1), c(0, 0, 1, 1, 2))
  scores <- matrix(c(9, 1:4, 0, 2, 1, 2, 1), 5)
  terms  <- .person_fit_terms(scores, gone, own = 1)
  expect_identical(unname(terms$labels), c("s(s1, k = 4)", "s2", "m1", "m2"))
  expect_equal(terms$data$s1, c(4, 1:4))                     # the observed person is limited
})

test_that("fitting again: the last fit, more careless persons found, a failing refit", {
  skip_on_cran()
  fit <- pf_fit("cont")
  one <- pf_run(fit)
  res <- pf_run(fit, refit = TRUE)
  expect_gt(sum(res$removed), 0)
  rounds <- pf_meta(res)$rounds
  expect_identical(rounds$round, seq_len(nrow(rounds)))
  expect_identical(rounds$removed[nrow(rounds)], sum(res$removed))
  expect_lte(rounds$changed[nrow(rounds)], 0.01)
  expect_equal(rounds$changed[nrow(rounds)], mean((res$p_value <= 0.01) != res$removed))
  # the model without these persons, fitted by hand, and all persons
  new <- pf_groups(lavaan::cfa("f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6",
                               .hs_cont()[!res$removed, ]))[[1]]$par
  y <- pf_groups(fit)[[1]]$y
  expect_equal(res$d2, pf_distance(y, new)$d2, tolerance = 1e-4)
  ext <- pf_extreme(res)
  expect_equal(ext$d2, pf_extreme_hand(y, ext$scores, new)[, "d2"], tolerance = 1e-4)
  expect_gt(max(abs(ext$d2 - pf_extreme(one)$d2)), 0.1)

  found <- function(res) mean(res$p_value[1:100] <= 0.05)
  first <- pf_run(pf_fit("careless"))
  again <- pf_run(pf_fit("careless"), refit = TRUE)
  expect_gt(found(again), found(first) + 0.1)                # .99 and .78

  # not settled, then no fit at all
  local_mocked_bindings(.person_fit_refit = utils::modifyList(.person_fit_refit,
                                                              list(rounds = 1L, change = -1)))
  expect_warning(pf_run(fit, refit = TRUE), "not settled after 1 rounds")
  local_mocked_bindings(.item_fit_try = function(...) list(reason = "missing category"))
  expect_warning(failed <- pf_run(fit, refit = TRUE), "missing category.*original fit")
  expect_equal(failed$p_value, one$p_value)
  expect_false(any(failed$removed))
  expect_equal(pf_extreme(failed), pf_extreme(one))
})

test_that("a seed gives the same result with any number of workers and keeps the session's RNG", {
  skip_on_cran()
  local_restore_plan()
  set.seed(42)
  before <- .Random.seed
  res <- pf_run(pf_fit("ord"))
  expect_identical(.Random.seed, before)
  from_session <- function() {
    set.seed(3)
    person_fit(pf_fit("ord"), n_sim = 1000, plan = "sequential", verbose = FALSE)$p_value
  }
  expect_identical(from_session(), from_session())

  skip_if(exists(".__DEVTOOLS__", asNamespace("lavDiag")),
          "Workers load the installed lavDiag, not the code of load_all()")
  par <- person_fit(pf_fit("ord"), n_sim = 2000, seed = 1, plan = "multisession", workers = 2,
                    verbose = FALSE)
  expect_identical(par, res)
  expect_true(inherits(future::plan(), "sequential"))
})

test_that("plan = \"auto\" starts workers for long calculations only and keeps to the cores", {
  local_cran_cores()                                         # 2 cores, one of them left free
  par  <- pf_one_factor(rep(0.8, 40))
  y    <- matrix(1, 300, 40)
  jobs <- function(...) .person_fit_workers(list(par), list(y), ...)
  expect_identical(jobs(1e6, refit = FALSE), 1L)
  local_mocked_bindings(.n_local_workers = function(workers) 7L)
  expect_identical(jobs(1e4, refit = FALSE), 1L)
  expect_identical(jobs(1e5, refit = FALSE), 2L)             # 1e5 persons x 32 nodes x 40 items
  expect_identical(jobs(1e5, refit = TRUE), 4L)
  expect_identical(jobs(1e6, refit = FALSE), 7L)
  # six items have at most 4^6 patterns
  expect_identical(.person_fit_workers(list(pf_one_factor(rep(0.8, 6))), list(y[, 1:6]), 1e8, FALSE), 1L)
})

test_that("shares of flagged persons by factor scores equal a calculation by hand", {
  skip_on_cran()
  # One factor, 10 persons per point; the flagged ones have the largest distances
  s    <- rep(stats::qnorm(stats::ppoints(1000)), each = 10)
  z    <- (s - mean(s)) / stats::sd(s)
  hand <- function(d2, groups) {
    flagged <- rank(-d2, ties.method = "max") + 1 <= 0.05 * (length(d2) + 1)
    vapply(groups, function(g) mean(flagged[g]), 0)
  }
  inner <- list(z >= -2 & z < -1, z >= -1 & z < 0, z >= 0 & z < 1, z >= 1 & z < 2)
  set.seed(1)
  noise <- stats::rchisq(1e4, 5)
  equal <- .person_fit_shares(noise, cbind(s))
  expect_equal(equal$n, vapply(inner, sum, 0L))
  expect_equal(equal$share, hand(noise, inner))
  expect_false(any(equal$unequal))
  steep <- noise * exp(-z^2 / 2)
  res   <- .person_fit_shares(steep, cbind(3 + 2 * s))       # the scale of the scores has no influence
  expect_equal(res$share, hand(steep, inner))
  expect_identical(res$unequal, c(TRUE, FALSE, FALSE, TRUE))

  # The margin: 2 SE at the limits .025 and .075 are .014 and .024 with 500 persons, .003 and .005 with 10,000
  part <- function(n, share) {
    d2 <- rep(1, 2 * n)
    top <- c(seq_len(share[1] * n), n + seq_len(share[2] * n))
    d2[top] <- 9
    .person_fit_shares(d2, cbind(rep(c(-0.5, 0.5), each = n)))
  }
  share <- c(0.084, 0.014)
  few   <- part(500, share)
  many  <- part(10000, share)
  expect_equal(few$n, c(500, 500))                           # empty groups are left out
  expect_equal(few$share, share)
  expect_equal(many$share, share)
  expect_identical(few$unequal, c(FALSE, FALSE))
  expect_identical(many$unequal, c(TRUE, TRUE))

  # Two factors: only the distance from the mean shows that persons far from it are flagged too rarely
  set.seed(2)
  f    <- matrix(stats::rnorm(4e4), ncol = 2) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
  far  <- stats::mahalanobis(f, colMeans(f), stats::cov(f))
  d2   <- stats::rchisq(2e4, 5) * exp(-far / 8)
  q    <- stats::quantile(far, c(0.5, 0.8, 0.95))
  res  <- .person_fit_shares(d2, f)
  expect_equal(res$share[5:7], hand(d2, list(far < q[1], far >= q[1] & far < q[2], far >= q[2] & far < q[3])))
  expect_identical(which(res$unequal), 7L)
  # A copy of a score and a constant one add no component
  expect_equal(.person_fit_shares(d2, cbind(f[, 1], 0))$share, .person_fit_shares(d2, f[, c(1, 1)])$share)
  expect_null(.person_fit_shares(d2, 0 * f))
})

test_that("messages, warnings and errors about the reference and the items", {
  skip_on_cran()
  expect_message(person_fit(pf_fit("cont"), reference = "marginal"), "`reference` is not used")
  expect_no_message(person_fit(pf_fit("cont")))
  expect_error(pf_run(pf_fit("ord_na"), reference = "marginal"), "missing.*\"conditional\"")
  expect_warning(person_fit(.fit_bin(ordered = FALSE)), "b1, b2, b3, b4, b5, b6.*ordered = TRUE")
  # 301 persons, a smallest p-value of 1 / 2001
  expect_warning(expect_warning(pf_run(pf_fit("ord"), reference = "marginal", p_adjust = "holm"),
                                "at least 6,020"), "does not treat persons equally")
  # the scores determine the distance
  binary <- lavaan::cfa("F =~ b1 + b2 + b3", .make_bin_data(), ordered = TRUE)
  expect_no_warning(expect_error(pf_run(binary), "longer scale.*\"marginal\""))
  # 8 patterns: the largest distance is that of 8% of the persons who follow the model
  expect_warning(pf_run(binary, reference = "marginal"), "too few different answer patterns")
  local_mocked_bindings(.person_fit_standardize = function(job) {
    list(z = job$d2, explained = 0, warnings = c("step failure", "step failure"))
  })
  expect_warning(pf_run(pf_fit("ord")), "less accurate.*: step failure$")
})
