# Envelope for the ordered residual z-statistics (resid_qq()): the engine
# .resid_qq_reference() and its parts. The covariance matrix of the residual
# correlations and .global_envelope() are tested in
# test-resid_reference_helpers.R.

# Fits used by several tests, fitted once
.qq_cache <- new.env()
qq_fit <- function(nm) {
  if (is.null(.qq_cache[[nm]])) {
    .qq_cache[[nm]] <- switch(
      nm,
      ml           = .fit_hs_cont(),
      mlr          = .fit_hs_cont(estimator = "MLR"),
      mlm          = .fit_hs_cont(estimator = "MLM"),
      mg           = .fit_hs_cont(group = "school", group.equal = "loadings"),
      one_factor   = .fit_hs_cont(paste("f =~", paste0("x", 1:9, collapse = " + "))),
      ord          = .fit_hs_ord(),
      mixed        = .fit_mixed(),
      rescov       = .fit_rescov(),
      mixed_rescov = .fit_mixed_rescov()
    )
  }
  .qq_cache[[nm]]
}

# Independent computation of the envelope for the curves of .resid_qq_curves(): the mean of
# every curve is removed within each group, and the k = ceiling(0.1 m) lowest and highest of
# the m points of each group are compared. Limits and median on the scale of z.
qq_by_hand <- function(prep, n_draws, seed, level = 0.95) {
  sim  <- withr::with_seed(seed, .resid_qq_curves(prep, n_draws))
  z    <- prep$points$z
  g    <- prep$points$group
  used <- unlist(lapply(unique(g), function(i) {
    j <- which(g == i)
    k <- ceiling(length(j) / 10)
    c(utils::head(j, k), utils::tail(j, k))
  }))
  centre <- function(v) v - stats::ave(v, g)
  sim <- t(apply(sim, 1, centre))
  env <- .global_envelope(centre(z)[used], sim[, used], level, "two.sided")
  mean_z <- stats::ave(z, g)
  list(used = used, p_value = env$p_value, lower = env$lower + mean_z[used],
       upper = env$upper + mean_z[used], median = apply(sim, 2, stats::median) + mean_z)
}

# Input of .resid_qq_envelope() for given z-statistics, one vector per group, and factor B
qq_prep <- function(z, B) {
  group <- rep(names(z), lengths(z))
  rows  <- lapply(names(z), function(g) which(group == g))
  points <- tibble::tibble(
    group    = group,
    pair     = paste0("p", seq_along(group)),
    z        = unlist(lapply(z, sort), use.names = FALSE),
    expected = unlist(lapply(rows, function(j) stats::qnorm(stats::ppoints(length(j)))))
  )
  list(points = points, B = B, se = rep(1, nrow(B)), near_zero = .resid_qq_near_zero, rows = rows)
}

# Standard errors of lavaan for the pairs of .resid_cor_acov(), matched by name
qq_lav_se <- function(resid, pairs) {
  if (!"group" %in% names(resid)) resid$group <- "1"
  resid$se[match(paste(pairs$group, pairs$pair), paste(resid$group, resid$pair))]
}

# ---- Result ------------------------------------------------------------------

test_that(".resid_qq_reference() returns one row per point with the observed z", {
  x <- .resid_qq_reference(qq_fit("ml"), n_draws = 200, seed = 1)
  expect_s3_class(x, "tbl_df")
  expect_named(x, c("group", "pair", "z", "expected", "median", "tail", "lower", "upper",
                    "p_value"))
  expect_type(x$group, "character")
  expect_type(x$pair, "character")
  expect_type(x$tail, "character")
  for (v in setdiff(names(x), c("group", "pair", "tail"))) expect_type(x[[v]], "double")
  expect_identical(x$group, rep("1", 36))

  for (nm in c("ml", "mlr", "ord", "mixed")) {
    x <- .resid_qq_reference(qq_fit(nm), n_draws = 200, seed = 1)
    r <- resid_cor(qq_fit(nm))
    expect_identical(x$z, sort(r$z), info = nm)
    expect_identical(x$z, r$z[match(x$pair, r$pair)], info = nm)
    expect_equal(x$expected, stats::qnorm(stats::ppoints(nrow(r))), info = nm)
    expect_true(all(is.finite(x$median)), info = nm)
    # limits for the lowest and highest 10 percent, rounded up
    m <- nrow(r)
    k <- c(ml = 4, mlr = 4, ord = 4, mixed = 2)[[nm]]
    expect_identical(x$tail, rep(c("lower", NA, "upper"), c(k, m - 2 * k, k)), info = nm)
    expect_identical(is.finite(x$lower), !is.na(x$tail), info = nm)
    expect_identical(is.finite(x$upper), !is.na(x$tail), info = nm)
    x <- x[!is.na(x$tail), ]
    expect_true(all(x$lower <= x$median & x$median <= x$upper), info = nm)
    expect_length(unique(x$p_value), 1)
    expect_true(x$p_value[1] > 0 && x$p_value[1] <= 1, info = nm)
  }
})

test_that("several groups are ordered separately and tested jointly", {
  skip_on_cran()
  fit <- qq_fit("mg")
  r   <- resid_cor(fit)
  x   <- .resid_qq_reference(fit, n_draws = 200, seed = 1)
  expect_equal(nrow(x), nrow(r))
  # groups in the order of the fit, not in alphabetical order
  expect_identical(x$group, rep(c("Pasteur", "Grant-White"), each = 36))
  for (g in unique(x$group)) {
    xg <- x[x$group == g, ]
    rg <- r[r$group == g, ]
    expect_identical(xg$z, sort(rg$z))
    expect_identical(xg$z, rg$z[match(xg$pair, rg$pair)])
    expect_equal(xg$expected, stats::qnorm(stats::ppoints(36)))
  }
  expect_length(unique(x$p_value), 1)
  # one test for the tails of both groups; the mean is removed in each group
  h <- qq_by_hand(.resid_qq_prepare(fit, "robust"), 200, seed = 1)
  expect_identical(h$used, c(1:4, 33:36, 37:40, 69:72))
  expect_identical(which(!is.na(x$tail)), h$used)
  expect_equal(x$p_value[1], h$p_value)
  expect_equal(x$lower[h$used], h$lower)
  expect_equal(x$upper[h$used], h$upper)
  expect_equal(x$median, h$median)
})

test_that("pairs without sampling variance are displayed at exactly zero", {
  skip_on_cran()
  none <- list(rescov = c("r1-r2", "r3-r4"), mixed_rescov = "y1-y3")
  for (nm in names(none)) {
    r <- resid_cor(qq_fit(nm))
    x <- .resid_qq_reference(qq_fit(nm), n_draws = 500, seed = 1)
    expect_setequal(x$pair, r$pair)
    i <- x$pair %in% none[[nm]]
    expect_identical(x$z[i], numeric(sum(i)))
    # lavaan: the residual itself, zero up to the precision of the optimizer
    expect_true(all(abs(r$z[r$pair %in% none[[nm]]]) < 1e-6))
    expect_identical(x$z[!i], r$z[match(x$pair[!i], r$pair)])
    expect_true(all(is.finite(as.matrix(x[c("z", "expected", "median")]))))
  }
  # one degree of freedom: two values below and two above the pairs at zero. One point per
  # tail
  x <- .resid_qq_reference(qq_fit("rescov"), n_draws = 500, seed = 1)
  expect_identical(which(x$z == 0), 3:4)
  expect_identical(x$tail, c("lower", rep(NA, 4), "upper"))
  expect_true(all(x$lower[c(1, 6)] < x$upper[c(1, 6)]))
})

# ---- Simulated statistic -------------------------------------------------------

test_that("the simulated curves are the displayed statistic of draws from N(0, B B')", {
  # a second chunk continues the stream of random numbers
  for (nm in c("mg", "ml", "mixed_rescov")) {
    fit  <- qq_fit(nm)
    acov <- .resid_cor_acov(fit, "data")
    se   <- qq_lav_se(resid_cor(fit), acov$pairs)
    prep <- .resid_qq_prepare(fit, "robust")
    x    <- withr::with_seed(4, .resid_qq_curves(prep, 40, chunk = 25L))

    u <- withr::with_seed(4, rbind(matrix(stats::rnorm(25 * acov$rank), 25),
                                   matrix(stats::rnorm(15 * acov$rank), 15)))
    y <- t(apply(u, 1, function(u) {
      e <- as.vector(acov$B %*% u)
      z <- ifelse(abs(e) < 1e-4, e, e / se)
      unlist(lapply(unique(acov$pairs$group), function(g) sort(z[acov$pairs$group == g])))
    }))
    expect_equal(x, y, tolerance = 1e-10, info = nm)
  }
})

test_that("small residuals are not divided by their standard error, as in lavaan", {
  # lavaan: the pair o2-o3 of this fit has |cor| < 1e-4
  r <- resid_cor(qq_fit("mixed"))
  small <- abs(r$cor) < 1e-4
  expect_identical(r$pair[small], "o2-o3")
  expect_gt(r$se[small], 0.01)
  expect_identical(r$z[small], r$cor[small])
  expect_equal(r$z[!small], (r$cor / r$se)[!small])
  # The rule applies to the residual correlation. In these units every residual
  # covariance is below 1e-4, but no residual correlation is.
  d <- .hs_cont()
  d[paste0("x", 1:9)] <- d[paste0("x", 1:9)] / 100
  fit <- suppressWarnings(lavaan::cfa(.model_hs_ord, d))
  expect_lt(max(abs(lavaan::lavResiduals(fit, type = "raw", summary = FALSE)$cov)), 1e-4)
  r <- resid_cor(fit)
  expect_gt(min(abs(r$cor)), 1e-4)
  expect_equal(r$z, r$cor / r$se)

  # The first residual is 1e-4 u with standard error 1e-3, the third is zero
  prep <- list(B = rbind(c(1e-4, 0), c(0, 1), 0), se = c(1e-3, 0.5, 1),
               near_zero = .resid_qq_near_zero, rows = list(1L, 2L, 3L))
  x <- withr::with_seed(1, .resid_qq_curves(prep, 100))
  u <- withr::with_seed(1, matrix(stats::rnorm(200), 100))
  below <- abs(u[, 1]) < 1
  expect_true(any(below) && any(!below))
  expect_equal(x[below, 1], 1e-4 * u[below, 1])
  expect_equal(x[!below, 1], u[!below, 1] / 10)
  expect_equal(x[, 2], 2 * u[, 2])
  expect_identical(x[, 3], numeric(100))
  # without the rule
  prep$near_zero <- 0
  expect_equal(withr::with_seed(1, .resid_qq_curves(prep, 100))[, 1], u[, 1] / 10)
})

test_that("robust reference: simulated residuals are divided by lavaan's standard errors", {
  # standard errors from the data, with the information that lavaan uses for the fit:
  # unit variance
  info <- c(mlr = "observed", mlm = "expected", ord = "expected", mixed = "expected")
  for (nm in names(info)) {
    prep <- .resid_qq_prepare(qq_fit(nm), "robust", info[[nm]])
    expect_equal(rowSums(prep$B^2) / prep$se^2, rep(1, nrow(prep$B)), tolerance = 1e-8, info = nm)
  }
  # ML with se = "standard": lavaan's standard errors assume normal data
  fit  <- qq_fit("ml")
  prep <- .resid_qq_prepare(fit, "robust")
  acov <- .resid_cor_acov(fit, "data")
  lav  <- qq_lav_se(resid_cor(fit), acov$pairs)
  expect_equal(prep$se, lav)
  expect_equal(rowSums(prep$B^2) / prep$se^2, (acov$se / lav)^2, tolerance = 1e-10)
  expect_gt(max(abs(rowSums(prep$B^2) / prep$se^2 - 1)), 0.1)
})

test_that("`information` changes the draws, not the divisors or the displayed points", {
  skip_on_cran()
  # MLR: lavaan's standard errors use the observed information
  fit  <- qq_fit("mlr")
  a    <- .resid_qq_prepare(fit, "robust", "observed")
  b    <- .resid_qq_prepare(fit, "robust")
  acov <- .resid_cor_acov(fit, "data", "expected")
  lav  <- qq_lav_se(resid_cor(fit), acov$pairs)
  expect_identical(b$B, acov$B)
  expect_equal(b$se, lav)
  expect_equal(rowSums(b$B^2) / b$se^2, (acov$se / lav)^2, tolerance = 1e-10)
  expect_gt(max(abs(rowSums(b$B^2) / b$se^2 - 1)), 0.01)
  same <- setdiff(names(a), "B")
  expect_identical(b[same], a[same])

  # the engine passes it on
  expect_identical(.resid_qq_reference(fit, n_draws = 200, seed = 1, information = "observed"),
                   .resid_qq_envelope(a, 0.95, 200, seed = 1))
  expect_identical(.resid_qq_reference(fit, n_draws = 200, seed = 1),
                   .resid_qq_envelope(b, 0.95, 200, seed = 1))
  # no effect for least squares
  expect_identical(.resid_qq_prepare(qq_fit("ord"), "robust", "observed"),
                   .resid_qq_prepare(qq_fit("ord"), "robust"))
})

test_that("the engine warns about MCAR and rejects normal theory with observed information", {
  skip_on_cran()
  fit <- .fit_hs_cont(missing = "ml", n_miss = 30)
  expect_warning(.resid_qq_reference(fit, n_draws = 20, seed = 1), class = "lavdiag_mcar_warning")
  expect_no_warning(.resid_qq_reference(fit, n_draws = 20, seed = 1, information = "observed"))
  expect_error(.resid_qq_reference(qq_fit("ml"), "normal", information = "observed"),
               "`information = \"observed\"` is not available", fixed = TRUE)
})

test_that("normal reference: simulated z-statistics have unit variance", {
  fit  <- qq_fit("ml")
  prep <- .resid_qq_prepare(fit, "normal")
  expect_equal(rowSums(prep$B^2) / prep$se^2, rep(1, 36), tolerance = 1e-8)
  expect_equal(prep$se, .resid_cor_acov(fit, "model")$se)
  # the displayed z-statistics are still those of lavaan
  expect_identical(prep$points$z, sort(resid_cor(fit)$z))
  # pairs without sampling variance: the residuals within a factor of three
  # indicators when the factors are uncorrelated
  prep <- .resid_qq_prepare(.fit_hs_cont(orthogonal = TRUE), "normal")
  expect_equal(sum(prep$points$z == 0), 9)
  expect_equal(sum(rowSums(prep$B^2) == 0), 9)
  expect_true(all(prep$se > 0))
})

test_that("normal reference: an error for ML with standard errors from the data", {
  skip_on_cran()
  se <- c(mlr = "robust.huber.white", mlm = "robust.sem")
  for (nm in names(se)) {
    msg <- paste0("robust standard errors (se = \"", se[[nm]], "\")")
    expect_error(.resid_qq_reference(qq_fit(nm), "normal"), msg, fixed = TRUE)
    expect_error(.resid_qq_reference(qq_fit(nm), "normal"),
                 "Use `resid_qq(fit, reference = \"robust\", information = \"expected\")`.",
                 fixed = TRUE)
    # the hopper plot does not use z-statistics
    expect_no_error(.hopper_reference(qq_fit(nm), reference = "normal", n_draws = 20, seed = 1))
  }
  expect_error(.resid_qq_prepare(.fit_hs_cont(se = "robust.sem"), "normal"), "robust standard")
  # not for a normal-theory reference that does not exist at all
  expect_error(.resid_qq_prepare(qq_fit("mixed"), "normal"), "categorical indicators")
})

test_that("normal reference: an error for missing values and for the observed information", {
  skip_on_cran()
  start <- "`reference = \"normal\"` is not available for the Q-Q plot of a model "
  end   <- " Use `resid_qq(fit, reference = \"robust\", information = \"expected\")`."
  values   <- "fitted to data with missing values (missing = \"%s\"): "
  observed <- paste0("whose standard errors use the observed information matrix ",
                     "(information = \"observed\"%s): ")
  uses     <- "this reference uses the expected one."
  cases <- list(
    list(.fit_hs_cont(missing = "ml", n_miss = 30), sprintf(values, "ml"),
         "the standard errors of its z-statistics use the observed information matrix, but ", uses),
    list(.fit_hs_cont(missing = "ml.x", n_miss = 30), sprintf(values, "ml.x"),
         "the standard errors of its z-statistics use the observed information matrix, but ", uses),
    list(.fit_hs_cont(missing = "ml", n_miss = 30, information = "expected"),
         sprintf(values, "ml"),
         "how often this reference rejects correct models of this kind has not been studied."),
    list(.fit_hs_cont(missing = "ml"),
         sprintf(observed, ", the default of lavaan with missing = \"ml\""), uses),
    list(.fit_hs_cont(information = "observed"), sprintf(observed, ""), uses),
    # the first element is the one that lavaan uses for standard errors
    list(.fit_hs_cont(information = c("observed", "expected")), sprintf(observed, ""), uses)
  )
  for (case in cases) {
    msg <- paste0(start, paste(unlist(case[-1]), collapse = ""))
    expect_error(.resid_qq_prepare(case[[1]], "normal"), msg, fixed = TRUE)
  }
  # the engine adds what to do instead
  for (case in cases) {
    msg <- paste0(start, paste(unlist(case[-1]), collapse = ""), end)
    expect_error(.resid_qq_reference(case[[1]], "normal", n_draws = 20), msg, fixed = TRUE)
  }
  # the robust reference and the hopper plot accept them; both warn about MCAR only where
  # values are missing
  for (case in cases[c(1, 3)]) {
    expect_warning(.resid_qq_reference(case[[1]], n_draws = 20, seed = 1),
                   class = "lavdiag_mcar_warning")
    expect_warning(.hopper_reference(case[[1]], reference = "normal", n_draws = 20, seed = 1),
                   class = "lavdiag_mcar_warning")
  }
  for (case in cases[4:6]) {
    expect_no_condition(.resid_qq_reference(case[[1]], n_draws = 20, seed = 1))
    expect_no_condition(.hopper_reference(case[[1]], reference = "normal", n_draws = 20, seed = 1))
  }
})

test_that("normal reference: available for ML with standard errors from the expected information", {
  skip_on_cran()
  se <- function(fit) {
    s <- lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE, summary = FALSE)$cov.se
    s[upper.tri(s)]
  }
  ml  <- qq_fit("ml")
  ref <- .resid_qq_prepare(ml, "normal")
  # These options do not change the information that lavaan uses for the standard errors of
  # the residuals: the second element of `information` is for the test statistic, and
  # `observed.information` has no effect without the observed one
  fits <- list(
    .fit_hs_cont(missing = "ml", information = "expected"),
    .fit_hs_cont(information = c("expected", "observed")),
    .fit_hs_cont(observed.information = "h1")
  )
  for (fit in fits) {
    expect_equal(se(fit), se(ml), tolerance = 1e-4)
    x <- .resid_qq_prepare(fit, "normal")
    expect_equal(x$points, ref$points, tolerance = 1e-3)
    # the fit with a mean structure has more columns in B
    expect_equal(tcrossprod(x$B), tcrossprod(ref$B), tolerance = 1e-4)
  }
  # these do, and they give the same standard errors
  observed <- se(.fit_hs_cont(information = "observed"))
  expect_gt(max(abs(observed / se(ml) - 1)), 0.1)
  expect_equal(se(.fit_hs_cont(information = c("observed", "expected"))), observed)
  expect_equal(se(.fit_hs_cont(information = "observed", observed.information = "h1")), observed)
  expect_equal(se(.fit_hs_cont(missing = "ml")), observed, tolerance = 1e-4)
})

test_that("normal reference: \"robust\" is recommended only if it is available for the fit", {
  skip_on_cran()   # a few of these cases are in test-resid_reference_advice.R
  saturated <- "f =~ x1 + x2 + x3"
  # one fit or more for each of the three reasons why "normal" is not available
  fits <- list(
    "se = \"bootstrap\"" =
      withr::with_seed(1, suppressWarnings(.fit_hs_cont(se = "bootstrap", bootstrap = 5))),
    "zero degrees of freedom" = .fit_hs_cont(saturated, estimator = "MLR"),
    "zero degrees of freedom" = .fit_hs_cont(saturated, missing = "ml", n_miss = 30),
    "bounds on parameters"    = .fit_hs_cont(information = "observed", bounds = "standard")
  )
  msg <- function(fit, ...) {
    tryCatch({
      .resid_qq_reference(fit, ..., n_draws = 20, seed = 1)
      "no error"
    }, error = conditionMessage)
  }
  for (i in seq_along(fits)) {
    expect_false(is.null(.resid_qq_no_normal(fits[[i]])))
    for (information in c("expected", "observed")) {
      normal <- msg(fits[[i]], "normal", information = information)
      expect_match(normal, names(fits)[i], fixed = TRUE)
      expect_no_match(normal, "Use `", fixed = TRUE)
      expect_identical(normal, msg(fits[[i]], "robust", information = information))
    }
  }
})

test_that("a model fitted to a covariance matrix has the normal reference or none", {
  skip_on_cran()
  s   <- stats::cov(.hs_cont()[paste0("x", 1:9)])
  fit <- lavaan::cfa(.model_hs_ord, sample.cov = s, sample.nobs = 301)
  x   <- .resid_qq_reference(fit, "normal", n_draws = 200, seed = 1)
  y   <- .resid_qq_reference(qq_fit("ml"), "normal", n_draws = 200, seed = 1)
  expect_equal(x$z, y$z, tolerance = 1e-3)
  expect_error(.resid_qq_reference(fit),
               "Use `resid_qq(fit, reference = \"normal\", information = \"expected\")`.",
               fixed = TRUE)

  # with the observed information, neither error may recommend the other reference
  fit <- lavaan::cfa(.model_hs_ord, sample.cov = s, sample.nobs = 301, information = "observed")
  for (ref in c("robust", "normal")) {
    expect_error(
      .resid_qq_reference(fit, ref),
      paste0("No reference band is available for the Q-Q plot of this model: `reference = ",
             "\"robust\"` needs the raw data, and the model was fitted to summary statistics. ",
             "`reference = \"normal\"` is not available for the Q-Q plot of a model whose ",
             "standard errors use the observed information matrix (information = \"observed\"): ",
             "this reference uses the expected one."),
      fixed = TRUE
    )
  }
})

test_that("the simulated residuals are those of the hopper plot for the same seed", {
  acov <- .resid_cor_acov(qq_fit("mg"), "data")
  prep <- .resid_qq_prepare(qq_fit("mg"), "robust")
  prep$se[] <- 1
  prep$near_zero <- 0
  x <- withr::with_seed(1, .resid_qq_curves(prep, 300))
  y <- withr::with_seed(1, .resid_reference_curves(acov$B, acov$pairs, 300, n_max = 36))$curves
  for (j in list(1:36, 37:72)) {
    expect_equal(t(apply(abs(x[, j]), 1, sort, decreasing = TRUE)), y[, j])
  }
})

# ---- Envelope and test ---------------------------------------------------------

test_that("the engine is the envelope of the tails of the centred curves", {
  for (nm in c("ml", "mg", "mixed_rescov")) {
    prep <- .resid_qq_prepare(qq_fit(nm), "robust")
    x    <- .resid_qq_envelope(prep, 0.9, 199, seed = 3)
    h    <- qq_by_hand(prep, 199, seed = 3, level = 0.9)
    expect_identical(which(!is.na(x$tail)), h$used, info = nm)
    expect_equal(x$p_value, rep(h$p_value, nrow(x)), info = nm)
    expect_equal(x$lower[h$used], h$lower, info = nm)
    expect_equal(x$upper[h$used], h$upper, info = nm)
    expect_equal(x$median, h$median, info = nm)
  }
})

test_that("the mean of the z-statistics of a group is not tested", {
  prep <- .resid_qq_prepare(qq_fit("mg"), "robust")
  a <- .resid_qq_envelope(prep, 0.95, 199, seed = 1)
  shift <- ifelse(prep$points$group == "Pasteur", 3, -1)
  prep$points$z <- prep$points$z + shift
  b <- .resid_qq_envelope(prep, 0.95, 199, seed = 1)
  expect_identical(b$p_value, a$p_value)
  # the band moves with the points
  for (v in c("median", "lower", "upper")) expect_equal(b[[v]], a[[v]] + shift)
})

test_that("the tails are the lowest and highest 10 percent of each group, rounded up", {
  k <- function(m) {
    tail <- .resid_qq_tails(rep("a", m))
    i <- which(tail == "lower")
    expect_identical(i, seq_along(i))
    expect_identical(which(tail == "upper"), m + 1L - rev(i))
    length(i)
  }
  expect_identical(vapply(c(2L, 3L, 6L, 10L, 11L, 36L, 70L, 435L), k, 0L),
                   c(1L, 1L, 1L, 1L, 2L, 4L, 7L, 44L))
  # the groups are separate
  expect_identical(.resid_qq_tails(rep(c("b", "a"), c(3, 12))),
                   c("lower", NA, "upper", rep(c("lower", NA, "upper"), c(2, 8, 2))))
})

test_that("groups with two or three points have one point per tail", {
  withr::local_seed(1)
  B <- matrix(stats::rnorm(15), 5)
  prep <- qq_prep(list(a = c(-1, 2), b = c(-1, 0.5, 1)), B)
  x <- .resid_qq_envelope(prep, 0.95, 999, seed = 1)
  expect_identical(x$tail, c("lower", "upper", "lower", NA, "upper"))
  # two points: only their distance is left, so the limits are symmetric about the mean 0.5
  expect_equal(x$lower[1] - 0.5, 0.5 - x$upper[2])
  expect_equal(x$upper[1] - 0.5, 0.5 - x$lower[2])
  # the test of two points alone: rank of the distance among the simulated distances
  prep <- qq_prep(list(a = c(-1, 2)), B[1:2, ])
  x <- .resid_qq_envelope(prep, 0.95, 999, seed = 1)
  s <- withr::with_seed(1, .resid_qq_curves(prep, 999))
  d <- c(3, s[, 2] - s[, 1])
  r <- pmin(rank(d), 1001 - rank(d))
  expect_equal(x$p_value[1], mean(r <= r[1]))
})

test_that("positions without anything to compare are left out or are an error", {
  # A group with a single point: zero once the mean is removed
  withr::local_seed(1)
  B    <- matrix(stats::rnorm(39), 13)
  z    <- stats::rnorm(12)
  both <- .resid_qq_envelope(qq_prep(list(a = z, b = 2), B), 0.95, 199, seed = 1)
  one  <- .resid_qq_envelope(qq_prep(list(a = z), B[1:12, ]), 0.95, 199, seed = 1)
  expect_identical(both$tail[13], NA_character_)
  expect_identical(c(both$lower[13], both$upper[13]), c(NA_real_, NA_real_))
  expect_equal(both$median[13], 2)
  expect_equal(both[1:12, ], one)

  msg <- "nothing is left to compare"
  expect_error(.resid_qq_envelope(qq_prep(list(a = 2), B[1, , drop = FALSE]), 0.95, 19), msg)
  # z-statistics that are always equal, and pairs without sampling variance only
  expect_error(.resid_qq_envelope(qq_prep(list(a = c(1, 1)), B[c(1, 1), ]), 0.95, 19), msg)
  expect_error(.resid_qq_envelope(qq_prep(list(a = c(0, 0)), 0 * B[1:2, ]), 0.95, 19), msg)

  # One degree of freedom, two values below and two above 17 pairs at zero, whose mean is
  # always zero. Tails of three points. The zeros in them must not count as extreme because
  # of the mean of the observed values, which is zero only up to the optimizer's precision.
  B <- matrix(rep(c(-1, 0, 1), c(2, 17, 2)))
  x <- .resid_qq_envelope(qq_prep(list(a = B[, 1] + c(1e-7, rep(0, 20))), B), 0.95, 999, seed = 1)
  expect_identical(which(!is.na(x$tail)), c(1L, 2L, 20L, 21L))
  # P(|u| > 1) = 0.32, two-sided p-value 2 min(0.32, 0.68)
  expect_equal(x$p_value[1], 0.63, tolerance = 0.1)
})

test_that("a point is outside the envelope if and only if the test rejects", {
  skip_on_cran()
  # 1000 curves and level 0.95: at most 50 are left out
  outside <- function(x) any(x$z < x$lower | x$z > x$upper, na.rm = TRUE)
  fits <- c("ml", "mlr", "mg", "ord", "one_factor", "mixed", "mixed_rescov", "rescov")
  rejected <- vapply(fits, function(nm) {
    x <- .resid_qq_reference(qq_fit(nm), level = 0.95, n_draws = 999, seed = 1)
    expect_identical(outside(x), round(x$p_value[1] * 1000) <= 50, info = nm)
    outside(x)
  }, NA)
  expect_true(all(rejected[c("ml", "one_factor")]))
  expect_false(any(rejected[c("mixed", "mixed_rescov", "rescov")]))

  # Few curves, so that the observed one is often a limit itself: adding its mean must not
  # move a point across the limit by a rounding error
  prep <- .resid_qq_prepare(qq_fit("mixed"), "robust")
  at_limit <- vapply(1:200, function(seed) {
    x <- .resid_qq_envelope(prep, 0.8, 19, seed = seed)
    expect_identical(outside(x), round(x$p_value[1] * 20) <= 4)
    any(x$z == x$lower | x$z == x$upper, na.rm = TRUE)
  }, NA)
  expect_gt(sum(at_limit), 10)
})

test_that("a grossly misspecified model gives a small p-value", {
  # one factor instead of three
  for (ref in c("robust", "normal")) {
    x <- .resid_qq_reference(qq_fit("one_factor"), reference = ref, n_draws = 999, seed = 1)
    expect_lt(x$p_value[1], 0.01)
    expect_gt(x$z[36], x$upper[36])
  }
})

test_that("tails that are too long or too short count as extreme", {
  prep <- .resid_qq_prepare(qq_fit("mixed"), "robust")
  p <- function(factor) {
    prep$points$z <- factor * prep$points$z
    .resid_qq_envelope(prep, 0.95, 999, seed = 1)$p_value[1]
  }
  expect_gt(p(1), 0.05)
  expect_lt(p(5), 0.05)
  expect_lt(p(0.05), 0.05)
})

test_that("the envelope can be recomputed without the fit", {
  fit  <- qq_fit("mixed")
  prep <- .resid_qq_prepare(fit, "robust")
  a <- .resid_qq_reference(fit, level = 0.9, n_draws = 300, seed = 8)
  local_mocked_bindings(.resid_ref_observed = function(...) stop("the fit was used"))
  expect_identical(.resid_qq_envelope(prep, level = 0.9, n_draws = 300, seed = 8), a)
  # a higher level gives wider limits for the same draws
  b <- .resid_qq_envelope(prep, level = 0.99, n_draws = 300, seed = 8)
  i <- which(!is.na(a$tail))
  expect_length(i, 4)
  expect_true(all(b$lower[i] <= a$lower[i] & b$upper[i] >= a$upper[i]))
  expect_true(any(b$lower[i] < a$lower[i]) && any(b$upper[i] > a$upper[i]))
})

test_that("`seed` makes the result reproducible and leaves the session's RNG alone", {
  skip_on_cran()
  fit <- qq_fit("mixed")
  withr::local_seed(5)
  before <- .Random.seed
  a <- .resid_qq_reference(fit, n_draws = 200, seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(.resid_qq_reference(fit, n_draws = 200, seed = 1), a)
  b <- .resid_qq_reference(fit, n_draws = 200, seed = 2)
  expect_false(identical(b$lower, a$lower))
  expect_false(identical(b$upper, a$upper))
  # without a seed, the generator of the session is used and advanced
  x <- .resid_qq_reference(fit, n_draws = 200)
  expect_false(identical(.Random.seed, before))
  set.seed(5)
  expect_identical(.resid_qq_reference(fit, n_draws = 200), x)
})

# ---- Displayed set and errors --------------------------------------------------

test_that("pairs without a finite z are left out of the observed and simulated curves", {
  skip_on_cran()
  original <- resid_cor
  local_mocked_bindings(resid_cor = function(...) {
    r <- original(...)
    i <- which(r$pair == "x1-x4")
    r$z[i[length(i)]] <- NA            # in the last group of resid_cor()
    r
  })
  full <- original(qq_fit("mlr"))
  x <- .resid_qq_reference(qq_fit("mlr"), n_draws = 200, seed = 1)
  expect_equal(nrow(x), 35)
  expect_false("x1-x4" %in% x$pair)
  expect_identical(x$z, sort(full$z[full$pair != "x1-x4"]))
  expect_equal(x$expected, stats::qnorm(stats::ppoints(35)))
  # simulated: the curves of the remaining pairs
  acov <- .resid_cor_acov(qq_fit("mlr"), "data")
  keep <- acov$pairs$pair != "x1-x4"
  prep <- .resid_qq_prepare(qq_fit("mlr"), "robust")
  expect_identical(prep$B, acov$B[keep, ])
  expect_equal(prep$se, qq_lav_se(full, acov$pairs)[keep])

  # the number of points of the other group does not change
  x <- .resid_qq_reference(qq_fit("mg"), n_draws = 200, seed = 1)
  expect_identical(x$group, rep(c("Pasteur", "Grant-White"), c(35, 36)))
  expect_equal(x$expected, stats::qnorm(c(stats::ppoints(35), stats::ppoints(36))))

  local_mocked_bindings(resid_cor = function(...) dplyr::mutate(original(...), z = Inf))
  expect_error(.resid_qq_prepare(qq_fit("mlr"), "robust"), "None of the residual z-statistics")
})

test_that("without z-statistics of lavaan, cor / se is displayed and simulated", {
  original <- resid_cor
  r <- original(qq_fit("mixed"))
  for (drop in c(TRUE, FALSE)) {
    local_mocked_bindings(resid_cor = function(...) {
      dplyr::mutate(original(...), z = if (drop) NULL else NA_real_)
    })
    prep <- .resid_qq_prepare(qq_fit("mixed"), "robust")
    expect_equal(prep$points$z, sort(r$cor / r$se))
    # the rule for small residuals is lavaan's; it is not part of cor / se
    expect_identical(prep$near_zero, 0)
  }
  expect_error(.resid_qq_observed_z(r[c("pair", "cor")]), "neither `z` nor `se` are available")
  expect_error(.resid_qq_observed_z(dplyr::mutate(r, z = NA, se = NA)), "neither `z` nor `se`")
})

test_that("robust reference: a displayed z without a usable standard error is an error", {
  skip_on_cran()
  original <- resid_cor
  normal   <- .resid_qq_prepare(qq_fit("ml"), "normal")
  for (bad in list(NA_real_, 0, Inf)) {
    local_mocked_bindings(resid_cor = function(...) {
      dplyr::mutate(original(...), se = ifelse(.data$pair == "x1-x4", bad, .data$se))
    })
    expect_error(.resid_qq_prepare(qq_fit("ml"), "robust"), "standard error .* of x1-x4,")
    expect_error(.resid_qq_prepare(qq_fit("mg"), "robust"), "of x1-x4 in group Pasteur")
    # the normal reference divides by its own standard errors
    expect_identical(.resid_qq_prepare(qq_fit("ml"), "normal"), normal)
  }
})

test_that("models without a reference and invalid arguments are rejected", {
  fit <- qq_fit("mixed")
  expect_error(.resid_qq_reference(.fit_cont()), "zero degrees of freedom")
  expect_error(.resid_qq_reference(fit, reference = "normal"), "categorical indicators")
  expect_error(.resid_qq_reference(fit, reference = "none"), "should be one of")
  expect_error(.resid_qq_reference(fit, n_draws = 10), "at least 19")
  for (bad in list(0, 1.5, NA, "3", c(1, 2), Inf)) {
    expect_error(.resid_qq_reference(fit, n_draws = bad), "`n_draws` must be")
  }
  for (bad in list(0, 1, 95, NA_real_, "a", c(0.9, 0.95))) {
    expect_error(.resid_qq_reference(fit, level = bad), "`level` must be")
  }
  for (bad in list(1.5, "a", c(1, 2), NA_real_)) {
    expect_error(.resid_qq_reference(fit, seed = bad), "`seed` must be")
  }
  # before the slow part
  local_mocked_bindings(.resid_qq_prepare = function(...) stop("slow part"))
  expect_error(.resid_qq_reference(fit, n_draws = 10), "at least 19")
  # the model restricts the means only
  only_means <- suppressWarnings(
    .fit_hs_cont("f =~ x1 + x2 + x3\n x1 ~ m*1\n x2 ~ m*1", meanstructure = TRUE)
  )
  expect_error(.resid_ref_observed(only_means, "normal"), "variance of every residual")
})
