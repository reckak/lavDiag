# score_precision(): information and standard errors of factor and sum scores compared with lavaan, with published
# values and with sums computed without the helpers of the package.

.sp_cache <- new.env()
sp_cont <- "visual =~ x1 + x2 + x3 + x4\n speed =~ x7 + x8 + x9\n x1 ~~ x2"
sp_fit <- function(nm) {
  if (is.null(.sp_cache[[nm]])) {
    .sp_cache[[nm]] <- switch(
      nm,
      cont  = .fit_hs_cont(sp_cont, group = "school", meanstructure = TRUE),
      ord   = .fit_hs_ord("f =~ x1 + x2 + x3 + x4", first = 0L, std.lv = TRUE),
      theta = .fit_hs_ord("f =~ x1 + x2 + x3 + x4", first = 0L, std.lv = TRUE, parameterization = "theta"),
      mixed = .fit_binary_mixed()
    )
  }
  .sp_cache[[nm]]
}

# Items with standardized loadings and the same thresholds, categories 0, 1, ...
sp_one <- function(load, tau, phi = 1) {
  p <- length(load)
  list(lambda = load / sqrt(phi), nu = rep(0, p), Theta = diag(1 - load^2), ord = rep(TRUE, p),
       tau = rep(list(tau), p), values = rep(list(seq(0, length(tau))), p), sign = rep(1, p), shift = rep(0, p),
       alpha = 0, phi = phi)
}
sp_total <- function(x) attr(x, "lavdiag_score_precision_total")

# Information of the answers by numerical derivatives, straight from the formula of the model
sp_numeric <- function(est, items, eta, h = 1e-4) {
  rowSums(vapply(items, function(j) {
    tau  <- est$tau[startsWith(rownames(est$tau), paste0(j, "|")), 1]
    prob <- function(eta) {
      z <- outer(eta, tau, function(eta, tau) (tau - est$nu[j, 1] - est$lambda[j, 1] * eta) / sqrt(est$theta[j, j]))
      cbind(pnorm(z), 1) - cbind(0, pnorm(z))
    }
    rowSums(((prob(eta + h) - prob(eta - h)) / (2 * h))^2 / prob(eta))
  }, numeric(length(eta))))
}

test_that("continuous items: standard errors equal those of Bartlett scores in lavaan", {
  fit <- sp_fit("cont")
  res <- score_precision(fit, length.out = 3)
  expect_s3_class(res, c("lavdiag_score_precision", "tbl_df"), exact = FALSE)
  expect_named(res, c(".gid", ".group", "factor", "score", "eta", "expected", "sem", "information", "se",
                      "reliability", "efficiency"))
  expect_identical(res$.gid, rep(1:2, each = 12))
  expect_identical(res$.group, rep(c("Pasteur", "Grant-White"), each = 12))
  expect_identical(res$factor, rep(rep(c("visual", "speed"), each = 6), 2))
  expect_identical(res$score, rep(rep(c("factor", "sum"), each = 3), 4))

  se  <- attr(lavaan::lavPredict(fit, method = "Bartlett", se = "standard"), "se")
  est <- lavaan::lavInspect(fit, "est")
  for (g in 1:2) {
    for (k in c("visual", "speed")) {
      own  <- rownames(est[[g]]$lambda)[est[[g]]$lambda[, k] != 0]
      phi  <- est[[g]]$psi[k, k]
      rows <- res[res$.gid == g & res$factor == k, ]
      expect_equal(unique(rows$se[rows$score == "factor"]), unname(se[[g]][1, k]), tolerance = 1e-6)
      # The sum score is a linear function of the items
      mean <- sum(est[[g]]$nu[own, ])
      b    <- sum(est[[g]]$lambda[own, k])
      v    <- sum(est[[g]]$theta[own, own])
      rows <- rows[rows$score == "sum", ]
      expect_equal(rows$eta, c(-3, 0, 3) * sqrt(phi))
      expect_equal(rows$expected, mean + b * rows$eta)
      expect_equal(rows$sem, rep(sqrt(v), 3))
      expect_equal(rows$se, rep(sqrt(v) / b, 3))
      total <- sp_total(res)[sp_total(res)$.gid == g & sp_total(res)$factor == k, ]
      expect_equal(total$r2_factor, unname(phi / (phi + c(se[[g]][1, k]^2, v / b^2))), tolerance = 1e-6)
      expect_equal(total$reliability, c(NA, phi * b^2 / (phi * b^2 + v)), tolerance = 1e-6)
      expect_identical(total$n_items, rep(length(own), 2))
    }
    # Scores from all items: the weights of the regression scores in lavaan, and the moments that the model implies
    y     <- lavaan::lavInspect(fit, "data")[[g]]
    score <- lavaan::lavPredict(fit, method = "regression")[[g]]
    w     <- qr.coef(qr(cbind(1, y)), score)[-1, ]
    sigma <- lavaan::lavInspect(fit, "sigma")[[g]]
    both  <- diag(t(w) %*% est[[g]]$lambda %*% est[[g]]$psi)^2 / (diag(t(w) %*% sigma %*% w) * diag(est[[g]]$psi))
    total <- sp_total(res)[sp_total(res)$.gid == g, ]
    expect_equal(total$r2_all_items, as.vector(rbind(both, NA)), tolerance = 1e-6)
  }
})

test_that("ordinal items: published reliabilities and values computed by hand", {
  # Green & Yang (2009), Table 1
  expect_equal(.score_precision_total(sp_one(rep(0.8, 4), 0), "sum")$reliability, 0.760, tolerance = 6e-4)
  expect_equal(.score_precision_total(sp_one(rep(0.8, 4), qnorm(1:4 / 5)), "sum")$reliability, 0.850,
               tolerance = 6e-4)
  # Values of dev/research_notes/score_precision_checks.R
  one  <- sp_one(c(0.80, 0.75, 0.70, 0.65, 0.60, 0.55), c(0, 0.6, 1.2, 1.8))
  rows <- .score_precision_rows(one, c(-2, 0, 2), c("factor", "sum"))
  expect_equal(round(rows$information, 3), c(0.758, 4.529, 5.018, 0.635, 4.045, 4.450))
  expect_equal(round(rows$expected[4:6], 3), c(0.293, 4.570, 16.012))
  expect_equal(round(rows$sem[4:6], 3), c(0.614, 2.238, 2.665))

  fit <- sp_fit("ord")
  res <- score_precision(fit, length.out = 7)
  f   <- res[res$score == "factor", ]
  expect_equal(f$information, sp_numeric(lavaan::lavInspect(fit, "est"), paste0("x", 1:4), f$eta), tolerance = 1e-5)
  expect_true(all(res$efficiency <= 1 + 1e-12))
})

test_that("mixed items: the information of both parts adds up", {
  fit <- sp_fit("mixed")
  est <- lavaan::lavInspect(fit, "est")
  res <- score_precision(fit, length.out = 5)
  f   <- res[res$score == "factor", ]
  con <- paste0("c", 1:3)
  expect_equal(
    f$information,
    sp_numeric(est, paste0("o", 1:3), f$eta) + sum(est$lambda[con, 1]^2 / diag(est$theta)[con]),
    tolerance = 1e-5
  )
  expect_true(all(res$efficiency <= 1 + 1e-12))
})

test_that("arguments that cannot be used give clear errors", {
  fit <- sp_fit("cont")
  expect_error(score_precision(fit, factors = "nobody"), "not found in the model: nobody.*visual, speed")
  expect_error(score_precision(fit, factors = 1), "`factors` must be")
  expect_error(score_precision(fit, range = c(1, -1)), "`range` must be")
  expect_error(score_precision(fit, range = c(-Inf, 1)), "`range` must be")
  expect_error(score_precision(fit, length.out = 1), "`length.out` must be")
  expect_error(score_precision(fit, scores = "median"), "should be one of")
})

test_that("both parameterizations give the same table", {
  skip_on_cran()
  delta <- score_precision(sp_fit("ord"), length.out = 9)
  theta <- score_precision(sp_fit("theta"), length.out = 9)
  expect_equal(theta, delta, tolerance = 1e-3)
})

test_that("small probabilities far from the thresholds give finite information", {
  skip_on_cran()
  one <- sp_one(c(0.8, 0.7), c(-1, 1))
  at  <- .score_precision_at(one, c(-15, -9, 9, 15))
  expect_true(all(at$info > 0 & is.finite(at$info)))
  # The scale is symmetric, and the sum can at most be as informative as the answers
  expect_equal(at$info, rev(at$info))
  expect_true(all(at$info_sum <= at$info * (1 + 1e-10)))
  # Nothing is left at all
  rows <- .score_precision_rows(one, 200, c("factor", "sum"))
  expect_identical(rows$information, c(0, 0))
  expect_identical(rows$se, c(Inf, Inf))
  expect_identical(rows$efficiency, c(NA_real_, NA_real_))
})

test_that("factor scores as a whole: simulated persons agree with the sum over all patterns", {
  skip_on_cran()
  one <- sp_one(c(0.8, 0.7, 0.6, 0.9), c(-0.5, 0.8), phi = 2)
  eta <- seq(-7, 7, length.out = 801) * sqrt(2)
  w   <- dnorm(eta, 0, sqrt(2))
  joint <- matrix(w / sum(w), ncol = 1)
  for (j in 1:4) {
    p <- .score_precision_categories(one, j, eta)$p
    joint <- do.call(cbind, lapply(1:3, function(k) joint * p[, k]))
  }
  # Variance of the posterior means, divided by that of the factor
  exact <- sum(colSums(joint * eta)^2 / colSums(joint)) / 2
  expect_equal(.score_precision_factor_r2(one), exact, tolerance = 0.002)

  # A factor with many continuous items and a very weak ordinal one is close to the formula for continuous items
  one <- list(lambda = c(1, 1, 0.01), nu = c(2, 1, 0), Theta = diag(c(0.5, 0.5, 1)), ord = c(FALSE, FALSE, TRUE),
              tau = list(NULL, NULL, 0), values = list(NULL, NULL, 1:2), sign = c(1, 1, 1), shift = c(0, 0, 0),
              alpha = 3, phi = 1)
  expect_equal(.score_precision_factor_r2(one), 4 / 5, tolerance = 0.002)
})

# Parameters of one group as in R/score_precision_all_items_helpers.R
sp_params <- function(L, r, tau) {
  items <- paste0("y", seq_len(nrow(L)))
  both  <- c("a", "b")
  phi   <- matrix(c(1, r, r, 1), 2, dimnames = list(both, both))
  dimnames(L) <- list(items, both)
  list(L = L, Phi = phi, nu = stats::setNames(numeric(nrow(L)), items),
       Theta = `dimnames<-`(diag(1 - rowSums((L %*% phi) * L)), list(items, items)),
       ord = stats::setNames(!vapply(tau, is.null, NA), items), tau = stats::setNames(tau, items))
}

# Variances of the posterior means by the sum over all patterns and a grid of both factors. The values of a continuous
# item are cut into small steps
sp_exact <- function(p) {
  g     <- seq(-5, 5, length.out = 71)
  eta   <- as.matrix(expand.grid(g, g))
  w     <- exp(-rowSums((eta %*% solve(p$Phi)) * eta) / 2)
  joint <- matrix(w / sum(w), ncol = 1)
  for (j in names(p$ord)) {
    m    <- drop(eta %*% p$L[j, ])
    sd   <- sqrt(p$Theta[j, j])
    prob <- if (p$ord[[j]]) {
      above <- cbind(1, outer(m, p$tau[[j]], function(m, tau) pnorm((m - tau) / sd)), 0)
      above[, -ncol(above)] - above[, -1]
    } else {
      outer(m, seq(-4.5, 4.5, by = 0.3), function(m, y) 0.3 * dnorm(y, m, sd))
    }
    joint <- do.call(cbind, lapply(seq_len(ncol(prob)), function(k) joint * prob[, k]))
  }
  drop(crossprod(eta, joint)^2 %*% (1 / colSums(joint)))
}

test_that("factor scores from all items: simulated persons agree with the sum over all patterns", {
  skip_on_cran()
  # Steep items, a rare category and a continuous item
  tau <- list(c(-0.5, 1), c(1.8, 2.4), 0, c(0, 1), NULL)
  p   <- sp_params(cbind(c(0.95, 0.8, 0, 0, 0), c(0, 0, 0.5, 0.7, 0.6)), 0.7, tau)
  r2  <- vapply(c(a = "a", b = "b"), function(k) {
    own <- rownames(p$L)[p$L[, k] != 0]
    .score_precision_factor_r2(.score_precision_site(p, own, p$L[own, k], 1))
  }, 0)
  res <- .score_precision_all_items(p, r2)$r2
  expect_lt(max(abs(res - sp_exact(p))), 0.003)
  expect_gt(min(res - r2), 0.01)
  # An item that loads on both factors
  p   <- sp_params(cbind(c(0.95, 0.8, 0.4, 0, 0), c(0, 0, 0.4, 0.7, 0.6)), 0.7, tau)
  all <- .score_precision_with_seed(
    .score_precision_all_variance(p, .score_precision_all_simulate(p, 5000), c("a", "b"))
  )
  # Without the difference to the own items, the error of the simulation is larger
  expect_lt(max(abs(1 - colMeans(all) - sp_exact(p))), 0.01)
})

test_that("factor scores from all items: nothing to gain, and values that cannot be computed", {
  skip_on_cran()
  tau <- rep(list(c(-1, 1)), 4)
  L   <- cbind(c(0.8, 0.7, 0, 0), c(0, 0, 0.6, 0.5))
  r2  <- c(a = 0.123, b = 0.456)
  expect_identical(.score_precision_all_items(sp_params(L, 0, tau), r2)$r2, r2)
  p <- sp_params(L, 0.5, tau)
  p$Theta["y4", "y4"] <- 0
  expect_identical(unique(.score_precision_all_items(p, r2)$why), "ordinal items without residual variance (y4)")

  # One message, and the chosen factor keeps all other results
  fit <- .fit_hs_ord("a =~ x1 + x2 + x3\n b =~ x4 + x5 + x6 + x7\n x4 ~~ x7")
  expect_message(res <- score_precision(fit, factors = "a", length.out = 2),
                 "r2_all_items is NA\\) for a, because of residual covariances of ordinal items \\(x4 ~~ x7\\)")
  expect_identical(sp_total(res)$r2_all_items, c(NA_real_, NA_real_))
  expect_false(anyNA(sp_total(res)$r2_factor))
  expect_no_message(score_precision(fit, factors = "a", scores = "sum", length.out = 2))
})

test_that("the simulation does not depend on the random numbers of the session or change them", {
  skip_on_cran()
  fit <- sp_fit("ord")
  withr::local_seed(1, .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Box-Muller")
  before <- .Random.seed
  res    <- score_precision(fit, length.out = 2)
  expect_identical(.Random.seed, before)
  set.seed(2, kind = "Mersenne-Twister", normal.kind = "Inversion")
  expect_identical(score_precision(fit, length.out = 2), res)
})

test_that("items with negative loadings are reversed in the sum score", {
  skip_on_cran()
  d <- .hs_ord(first = 0L)
  d$x2 <- 2L - d$x2
  fit <- lavaan::cfa("f =~ x1 + x2 + x3 + x4", d, ordered = paste0("x", 1:4), std.lv = TRUE)
  expect_message(res <- score_precision(fit, length.out = 9), "negative loading: x2\\.")
  expect_equal(res, score_precision(sp_fit("ord"), length.out = 9), tolerance = 1e-3, ignore_attr = TRUE)
  expect_identical(attr(res, "lavdiag_score_precision_meta")$reversed, "x2")
  # Nothing to reverse without a sum score
  expect_no_message(score_precision(fit, scores = "factor", length.out = 2))

  # Continuous: the lowest and highest value over all groups
  d <- .hs_cont()
  d$x2 <- -d$x2
  fit <- lavaan::cfa(sp_cont, d, group = "school", meanstructure = TRUE)
  expect_message(res <- score_precision(fit, factors = "visual", length.out = 9), "x2")
  old <- score_precision(sp_fit("cont"), factors = "visual", length.out = 9)
  # -y becomes min(-y) + max(-y) + y
  expect_equal(res$expected, old$expected - sum(range(.hs_cont()$x2)), tolerance = 1e-5)
  columns <- c("eta", "sem", "information", "reliability", "efficiency")
  expect_equal(tibble::as_tibble(res)[columns], tibble::as_tibble(old)[columns], tolerance = 1e-5, ignore_attr = TRUE)

  # Negative loadings only, and signs that differ between groups
  group <- function(...) list(L = matrix(c(...), dimnames = list(c("a", "b"), "f")))
  expect_identical(.score_precision_reversed(list(group(-1, -2)), list(f = c("a", "b"))), character())
  expect_identical(.score_precision_reversed(list(group(1, 0), group(1, -2)), list(f = c("a", "b"))), "b")
  expect_error(.score_precision_reversed(list(group(1, 2), group(1, -2)), list(f = c("a", "b"))),
               "differs between the groups for b")
})

test_that("points = \"mean\" divides by the number of items, and factors without items are left out", {
  skip_on_cran()
  total <- score_precision(sp_fit("ord"), length.out = 3)
  mean  <- score_precision(sp_fit("ord"), points = "mean", length.out = 3)
  expect_equal(mean$expected, total$expected / 4)
  expect_equal(mean$sem, total$sem / 4)
  expect_identical(mean$se, total$se)

  fit <- .fit_hs_cont(paste(.model_hs_ord, "g =~ visual + textual + speed"), missing = "ml", n_miss = 30)
  expect_message(res <- score_precision(fit, length.out = 2), "no item loads on them directly: g")
  expect_identical(unique(res$factor), c("visual", "textual", "speed"))
  # The variance of a first-order factor includes the part that comes from `g`
  sd <- attr(res, "lavdiag_score_precision_meta")$groups$sd
  expect_equal(sd, unname(sqrt(diag(lavaan::lavInspect(fit, "cov.lv"))[1:3])))
  expect_error(score_precision(fit, factors = "g"), "No item loads directly on these `factors`: g")
})

test_that("models without a single answer about the precision give clear errors", {
  skip_on_cran()
  fit <- .fit_hs_cont("a =~ x1 + x2 + x3\n b =~ x4 + x5 + x6 + x1\n c =~ x7 + x8 + x9")
  expect_error(score_precision(fit), "a: its item\\(s\\) x1 also load.*select factors without this problem: c")
  expect_identical(unique(score_precision(fit, factors = "c")$factor), "c")
  fit <- .fit_hs_cont(paste(.model_hs_ord, "x1 ~~ x4"))
  expect_error(score_precision(fit), "visual: there are residual covariances.*x1 ~~ x4.*without this problem: speed")
  expect_error(score_precision(.fit_rescov()), "residual covariances of ordinal items.*r1 ~~ r2")
  # A single item, which lavaan takes as free of error
  fit <- .fit_hs_cont("a =~ x1\n b =~ x4 + x5 + x6")
  expect_error(score_precision(fit), "without residual variance: x1.*other factors: b")
  expect_identical(unique(score_precision(fit, factors = "b")$factor), "b")
  # With a residual variance, the sum is the item, and both scores are the same
  fit <- .fit_hs_cont("a =~ x1\n b =~ x4 + x5 + x6\n x1 ~~ 0.4 * x1")
  res <- score_precision(fit, factors = "a", length.out = 2)
  expect_equal(res$se, rep(sqrt(0.4), 4))
})

test_that("the precision as a whole is printed above the table for the rows that are left", {
  skip_on_cran()
  res <- score_precision(sp_fit("cont"), length.out = 2)
  out <- function(x) grep("^#   ", utils::capture.output(print(x)), value = TRUE)
  expect_length(out(res), 9)
  expect_match(out(res)[1], "group +factor +score +r2_factor +r2_all_items +reliability")
  one <- dplyr::filter(res, .data$.gid == 2, .data$factor == "speed", .data$score == "sum")
  expect_length(out(one), 2)
  # Scores from all items only if there are some that differ
  expect_match(out(one)[1], "r2_factor +reliability")
  r2 <- sp_total(res)$r2_factor[8]
  expect_match(out(one)[2], paste0("Grant-White +speed +sum +", .fnum(r2, 3)))
  # More rows than the limit
  expect_match(.score_precision_note(res, max_rows = 4)[7], "and 5 more")
  # Without the columns or the attributes
  expect_output(print(dplyr::select(res, "eta")), "tibble")
  # An object from before the column existed
  attr(res, "lavdiag_score_precision_total")$r2_all_items <- NULL
  expect_match(out(res)[1], "r2_factor +reliability")
  attr(res, "lavdiag_score_precision_total") <- NULL
  expect_length(out(res), 0)
})
