# Reference for the ordered absolute residual correlations (hopper_plot()):
# covariance matrix of the residual correlations, runtime guard, global envelope
# and the engine .hopper_reference().
#
# The standard errors are compared with lavaan::lavResiduals(). lavaan always uses the
# type of information of the fit. With this type, two of its definitions match
# .resid_cor_acov():
#   * gamma = "data": the default call, for fits with robust standard errors and for
#     the least-squares estimators;
#   * gamma = "model": h1_acov = "structured", for ML fits with se = "standard".
# The other type of information is compared with another fit of the same model that
# uses it: information = "expected" for MLR, estimator = "MLR" for ML.

# Fits used by several tests, fitted once
.rr_cache <- new.env()
rr_fit <- function(nm) {
  if (is.null(.rr_cache[[nm]])) {
    .rr_cache[[nm]] <- switch(
      nm,
      ml      = .fit_hs_cont(),
      mlr     = .fit_hs_cont(estimator = "MLR"),
      fiml    = .fit_hs_cont(missing = "ml", n_miss = 30),
      mg      = .fit_hs_cont(group = "school", group.equal = "loadings"),
      rescov  = .fit_rescov(),
      mixed   = .fit_mixed(),
      ord     = .fit_hs_ord()
    )
  }
  .rr_cache[[nm]]
}

# Type of information that the fit uses
rr_info <- function(fit) lavaan::lavInspect(fit, "options")$information[1]

# Without the warning that the expected information assumes MCAR, which has its own
# tests
no_mcar <- function(expr) suppressWarnings(expr, classes = "lavdiag_mcar_warning")

# Standard errors of lavaan::lavResiduals() for the rows of `pairs`
rr_lav_se <- function(fit, pairs, ...) {
  x <- lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE, summary = FALSE, ...)
  if (lavaan::lavInspect(fit, "ngroups") == 1L) x <- list("1" = x)
  unname(mapply(function(g, a, b) x[[g]]$cov.se[a, b], pairs$group, pairs$v1, pairs$v2))
}

# gamma = "data" against the default standard errors of lavaan for `ref`, by default
# the same fit and its type of information
expect_data_se <- function(fit, ref = fit, information = rr_info(ref)) {
  a <- .resid_cor_acov(fit, "data", information)
  expect_lt(max(abs(a$se - rr_lav_se(ref, a$pairs))), 1e-8)
  expect_equal(rowSums(a$B^2), a$se^2, tolerance = 1e-10)
  invisible(a)
}

# gamma = "model" against h1_acov = "structured" of `ref`, by default the same fit
expect_model_se <- function(fit, ref = fit, information = "expected") {
  a <- .resid_cor_acov(fit, "model", information)
  expect_lt(max(abs(a$se - rr_lav_se(ref, a$pairs, h1_acov = "structured"))), 1e-8)
  # positive semidefinite: B B' has the variances on its diagonal
  if (information == "expected") expect_equal(rowSums(a$B^2), a$se^2, tolerance = 1e-10)
  invisible(a)
}

.rr_x <- paste(.model_hs_ord, "\n visual ~ ageyr + sex\n textual ~ ageyr\n speed ~ visual")

# ---- .resid_cor_acov(): standard errors --------------------------------------

test_that("standard errors of the basic model types match lavResiduals()", {
  expect_model_se(rr_fit("ml"))
  expect_model_se(rr_fit("mg"))
  expect_data_se(rr_fit("mlr"))
  expect_data_se(rr_fit("ord"))
  expect_data_se(rr_fit("mixed"))
})

test_that("normal theory: standard errors of ML match lavResiduals(h1_acov = 'structured')", {
  skip_on_cran()
  expect_model_se(.fit_hs_cont(meanstructure = TRUE))
  expect_model_se(.fit_hs_cont(se = "none", test = "none"))
  expect_model_se(.fit_hs_cont(likelihood = "wishart"))
  expect_model_se(.fit_hs_cont(.rr_x, orthogonal.x = FALSE, fixed.x = TRUE))
})

test_that("normal theory: expected information, whatever the fit uses", {
  skip_on_cran()
  strong <- c("loadings", "intercepts")

  # Complete data: the reference of the plain ML fit of the same model
  same_as_ml <- function(...) {
    ml <- .fit_hs_cont(...)
    a  <- .resid_cor_acov(ml, "model")
    expect_identical(rr_info(ml), "expected")
    for (fit in list(
      .fit_hs_cont(..., estimator = "MLR"),
      .fit_hs_cont(..., information = "observed")
    )) {
      expect_identical(rr_info(fit), "observed")
      b <- expect_model_se(fit, ref = ml)
      expect_equal(tcrossprod(b$B), tcrossprod(a$B), tolerance = 1e-8)
      # not the matrix of the fit's own information
      expect_gt(max(abs(.resid_cor_acov(fit, "model", "observed")$se / b$se - 1)), 0.01)
    }
  }
  same_as_ml()
  same_as_ml(group = "school", group.equal = strong)
  expect_model_se(.fit_hs_cont(estimator = "MLM"), ref = rr_fit("ml"))
  expect_model_se(.fit_hs_cont(.rr_x, estimator = "MLR", fixed.x = TRUE),
                  ref = .fit_hs_cont(.rr_x, fixed.x = TRUE))

  # Missing values: the same model fitted with information = "expected"
  fiml <- function(...) .fit_hs_cont(missing = "ml", n_miss = 30, ...)
  expect_identical(rr_info(rr_fit("fiml")), "observed")
  a <- expect_model_se(rr_fit("fiml"), ref = fiml(information = "expected"))
  expect_equal(.resid_cor_acov(fiml(estimator = "MLR"), "model")$se, a$se, tolerance = 1e-8)
  expect_model_se(fiml(group = "school", group.equal = strong),
                  ref = fiml(group = "school", group.equal = strong, information = "expected"))
})

test_that("normal theory with the observed information, as in lavResiduals()", {
  skip_on_cran()
  # used by the guard only
  expect_model_se(rr_fit("fiml"), information = "observed")
  expect_model_se(.fit_hs_cont(information = "observed"), information = "observed")
  expect_model_se(.fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"),
                               missing = "ml", n_miss = 30), information = "observed")
})

test_that("the expected information is the default, whatever the fit uses", {
  # lavaan's standard errors for the same model fitted with information = "expected"
  expect_expected_se <- function(...) {
    fit <- .fit_hs_cont(...)
    expect_identical(rr_info(fit), "observed")
    a <- expect_data_se(fit, ref = .fit_hs_cont(..., information = "expected"))
    expect_identical(a$information, "expected")
    expect_identical(.resid_cor_acov(fit), a)
    # not those of the fit itself
    expect_gt(max(abs(.resid_cor_acov(fit, "data", "observed")$se - a$se)), 0.01 * max(a$se))
  }
  expect_expected_se(estimator = "MLR")
  skip_on_cran()
  expect_expected_se(estimator = "MLR", group = "school",
                     group.equal = c("loadings", "intercepts"))
  expect_expected_se(estimator = "MLR", likelihood = "wishart")
  expect_expected_se(.rr_x, estimator = "MLR", fixed.x = TRUE)
  # missing = "ml" without missing values
  expect_expected_se(estimator = "MLR", missing = "ml")

  # weights and clusters
  d <- .hs_cont()
  withr::with_seed(1, {
    d$w  <- stats::runif(nrow(d), 0.5, 2)
    d$cl <- sample(rep(1:43, 7))
  })
  for (a in list(list(sampling.weights = "w"), list(cluster = "cl"))) {
    fit <- function(...) do.call(lavaan::cfa, c(list(.model_hs_ord, d, ...), a))
    expect_identical(rr_info(fit()), "observed")
    expect_data_se(fit(), ref = fit(information = "expected"))
  }
})

test_that("expected information with missing values: Q is that of lavaan", {
  skip_on_cran()
  # For a FIML fit with information = "expected", lavaan's standard errors have the
  # expected information in Q and in the sandwich estimator of Gamma, at the estimates
  # of the saturated model. lavTech(fit, "gamma") has the observed information there.
  fit  <- .fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30)
  ref  <- .fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30, information = "expected")
  sat  <- .fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30, h1.information = "unstructured")
  tech <- function(what) lavaan::lavTech(sat, paste0("h1.information.", what))[[1]]
  sandwich <- function(what) solve(tech(what)) %*% tech("first.order") %*% solve(tech(what))
  expect_equal(lavaan::lavTech(fit, "gamma")[[1]], sandwich("observed"), tolerance = 1e-8,
               ignore_attr = TRUE)
  a   <- .resid_cor_acov(fit)
  lav <- rr_lav_se(ref, a$pairs)
  expect_gt(max(abs(a$se / lav - 1)), 0.1)
  original <- .resid_ref_tech
  local_mocked_bindings(.resid_ref_tech = function(fit, what) {
    if (what == "gamma") list(sandwich("expected")) else original(fit, what)
  })
  expect_equal(.resid_cor_acov(fit)$se, lav, tolerance = 1e-8)
})

test_that("the observed information for fits that use the expected one", {
  # ML and MLR have the same estimates: lavaan's standard errors of the MLR fit
  expect_identical(rr_info(rr_fit("ml")), "expected")
  a <- expect_data_se(rr_fit("ml"), ref = rr_fit("mlr"))
  expect_identical(a$information, "observed")
  expect_gt(max(abs(.resid_cor_acov(rr_fit("ml"), "data")$se / a$se - 1)), 0.01)
  skip_on_cran()
  expect_data_se(.fit_hs_cont(estimator = "MLM"), ref = rr_fit("mlr"))
  expect_data_se(rr_fit("mg"), ref = .fit_hs_cont(estimator = "MLR", group = "school",
                                                  group.equal = "loadings"))
  # missing values: standard errors that are not robust, and information = "expected"
  mlr <- .fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30)
  expect_data_se(rr_fit("fiml"), ref = mlr)
  expect_data_se(.fit_hs_cont(missing = "ml", n_miss = 30, information = "expected"), ref = mlr)
})

test_that("`information` has no effect for the least-squares estimators", {
  for (nm in c("ord", "mixed", "rescov")) {
    a <- .resid_cor_acov(rr_fit(nm), "data", "expected")
    b <- .resid_cor_acov(rr_fit(nm), "data", "observed")
    same <- setdiff(names(a), "information")
    expect_identical(b[same], a[same], info = nm)
  }
})

test_that("h1.information = 'unstructured': one matrix, that of lavResiduals()", {
  skip_on_cran()
  # both types of information are evaluated at the sample moments, where they are equal
  fit <- .fit_hs_cont(estimator = "MLR", h1.information = "unstructured")
  a <- expect_data_se(fit, information = "expected")
  b <- expect_data_se(fit, information = "observed")
  expect_equal(a$se, b$se, tolerance = 1e-8)
})

test_that("complete-data ML estimates solve Delta' W (s - sigma) = 0 with the expected W", {
  skip_on_cran()
  # largest element of the left side for all groups, in terms of the free parameters
  condition <- function(fit, information) {
    parts <- .resid_ref_parts(fit, information)
    s <- lavaan::lavTech(fit, "sampstat")
    m <- lavaan::lavTech(fit, "implied")
    max(abs(Reduce(`+`, Map(function(wdk, s, m) {
      crossprod(wdk, c(as.vector(s$mean - m$mean), lavaan::lav_matrix_vech(s$cov - m$cov)))
    }, parts$WDK, s, m))))
  }
  for (fit in list(rr_fit("mlr"),
                   .fit_hs_cont(estimator = "MLR", group = "school", group.equal = "loadings"))) {
    expect_lt(condition(fit, "expected"), 1e-5)
    expect_gt(condition(fit, "observed"), 0.1)
  }
})

test_that("Gamma from the data: robust ML standard errors match lavResiduals()", {
  skip_on_cran()
  expect_data_se(.fit_hs_cont(estimator = "MLM"))
  expect_data_se(.fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30))
  expect_data_se(.fit_hs_cont(estimator = "MLM", group = "school", group.equal = "loadings"))
  expect_data_se(.fit_hs_cont(estimator = "MLR", group = "school",
                              group.equal = c("loadings", "intercepts"),
                              missing = "ml", n_miss = 30))
  expect_data_se(.fit_hs_cont(estimator = "MLR", likelihood = "wishart"))
})

test_that("Gamma from the data: standard errors of categorical and mixed models match lavResiduals()", {
  skip_on_cran()
  # saturated: all standard errors are zero
  expect_equal(expect_data_se(.fit_ord())$rank, 0L)
  expect_data_se(.fit_hs_ord(parameterization = "theta"))
  expect_data_se(.fit_hs_ord(group = "school", group.equal = c("loadings", "thresholds")))
  expect_data_se(.fit_mixed_mg())
  expect_data_se(rr_fit("rescov"))
  expect_data_se(.fit_mixed_rescov())
  d <- .hs_ord()
  withr::with_seed(2, for (v in paste0("x", 1:9)) d[[v]][sample.int(nrow(d), 30)] <- NA)
  expect_data_se(lavaan::cfa(.model_hs_ord, d, ordered = paste0("x", 1:9), missing = "pairwise"))
})

test_that("Gamma from the data: ULS and WLS standard errors match lavResiduals()", {
  skip_on_cran()
  ord <- paste0("x", 1:9)
  for (est in c("ULSMV", "WLS")) {
    expect_data_se(.fit_hs_cont(estimator = est))
    expect_data_se(.fit_hs_cont(estimator = est, group = "school", group.equal = "loadings"))
    expect_data_se(lavaan::cfa(.model_hs_ord, .hs_ord(), ordered = ord, estimator = est))
    expect_data_se(lavaan::cfa(.model_hs_ord, .hs_ord(), ordered = ord[1:3], estimator = est))
  }
  expect_data_se(.fit_hs_cont(estimator = "WLSMV", ordered = FALSE))
})

test_that("Gamma from the data: covariates, constraints, weights and clusters match lavResiduals()", {
  skip_on_cran()
  # fixed exogenous covariates: no sampling variance
  a <- expect_data_se(.fit_hs_cont(.rr_x, estimator = "MLR", fixed.x = TRUE))
  expect_identical(a$pairs$pair[a$se == 0], "ageyr-sex")
  expect_data_se(.fit_hs_cont(.rr_x, estimator = "ULSMV", fixed.x = TRUE))

  # linear and nonlinear equality constraints
  m <- "visual =~ x1 + a*x2 + e*x3\n textual =~ x4 + b*x5 + x6\n speed =~ x7 + d*x8 + x9\n"
  expect_data_se(.fit_hs_cont(paste(m, "b == 1.1*d + 0.05"), estimator = "MLM"))
  expect_data_se(.fit_hs_cont(paste(m, "b == d^2"), estimator = "MLM"))
  expect_data_se(.fit_hs_cont(paste(m, "b*d == a"), estimator = "MLR"))

  d <- .hs_cont()
  withr::with_seed(1, {
    d$w  <- stats::runif(nrow(d), 0.5, 2)
    d$cl <- sample(rep(1:43, 7))
  })
  expect_data_se(lavaan::cfa(.model_hs_ord, d, sampling.weights = "w"))
  expect_data_se(lavaan::cfa(.model_hs_ord, d, cluster = "cl", group = "school",
                             group.equal = "loadings"))
})

# ---- .resid_cor_acov(): structure --------------------------------------------

test_that(".resid_cor_acov() returns the documented structure", {
  fit <- rr_fit("mg")
  a <- .resid_cor_acov(fit, "data")
  expect_named(a, c("pairs", "B", "se", "rank", "n", "n_moments", "gamma", "information"))
  expect_s3_class(a$pairs, "tbl_df")
  expect_named(a$pairs, c("group", "v1", "v2", "pair", "scale"))
  # groups in the order of the fit, not in alphabetical order
  expect_identical(unique(a$pairs$group), lavaan::lavInspect(fit, "group.label"))
  expect_identical(unique(a$pairs$group), c("Pasteur", "Grant-White"))
  expect_equal(nrow(a$pairs), 72)
  expect_equal(dim(a$B), c(72, a$rank))
  expect_equal(a$n, 301)
  expect_equal(a$n_moments, 2 * (9 + 45))   # mean structure
  expect_equal(a$gamma, "data")
  expect_equal(a$information, "expected")
  # the pairs are those of resid_cor()
  r <- resid_cor(fit)
  expect_setequal(paste(a$pairs$group, a$pairs$pair), paste(r$group, r$pair))
  # Bentler scaling: sample standard deviations of the group
  s <- diag(lavaan::lavInspect(fit, "sampstat")[["Grant-White"]]$cov)
  i <- which(a$pairs$group == "Grant-White" & a$pairs$pair == "x2-x9")
  expect_equal(a$pairs$scale[i], unname(1 / sqrt(s["x2"] * s["x9"])))
  expect_identical(unique(.resid_cor_acov(rr_fit("ml"), "model")$pairs$group), "1")
})

test_that("B B' is the covariance matrix Q Gamma Q' / n, joint over groups", {
  # Written out for the full moment vector, without the shortcuts of the package
  fit <- .fit_hs_cont(estimator = "MLM", group = "school",
                      group.equal = c("loadings", "intercepts"))
  tech <- function(what) lavaan::lavTech(fit, what)
  bdiag <- lavaan::lav_matrix_bdiag
  n <- unlist(tech("nobs"))
  W <- bdiag(Map(`*`, tech("h1.information.expected"), n / sum(n)))
  G <- bdiag(Map(`/`, tech("gamma"), n))
  D <- do.call(rbind, tech("delta"))
  K <- tech("constraints.nullspace")
  Q <- diag(nrow(D)) - D %*% K %*% solve(t(K) %*% t(D) %*% W %*% D %*% K) %*% t(K) %*% t(D) %*% W
  rn <- unlist(tech("delta.rownames"), use.names = FALSE)
  row <- which(vapply(strsplit(rn, "~~"), function(x) length(x) == 2 && x[1] != x[2], NA))
  a <- .resid_cor_acov(fit, "data")
  V <- (Q %*% G %*% t(Q))[row, row] * tcrossprod(a$pairs$scale)
  expect_equal(tcrossprod(a$B), V, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(a$se, sqrt(diag(V)), tolerance = 1e-10)
  # the constraints across groups make the groups dependent
  g1 <- a$pairs$group == "Pasteur"
  expect_gt(max(abs(tcrossprod(a$B)[g1, !g1])), 1e-6)
})

test_that("the rank is bounded by the degrees of freedom, the pairs and N - 1", {
  # covariance structure with ample N: one dimension per degree of freedom
  expect_equal(.resid_cor_acov(rr_fit("ml"), "model")$rank, 24)
  expect_equal(.resid_cor_acov(rr_fit("ml"), "data")$rank, 24)
  expect_equal(.resid_cor_acov(rr_fit("rescov"), "data")$rank, 1)
  # fewer cases (50) than degrees of freedom (90): Gamma from the data has rank N - 1
  d <- withr::with_seed(1, {
    f <- stats::rnorm(50)
    as.data.frame(0.8 * f + 0.6 * matrix(stats::rnorm(50 * 15), 50))
  })
  fit <- lavaan::cfa(paste("f =~", paste(names(d), collapse = " + ")), d)
  expect_equal(.resid_cor_acov(fit, "data")$rank, 49)
  expect_equal(.resid_cor_acov(fit, "model")$rank, 90)
})

test_that("standard errors do not depend on the units of the variables", {
  d <- .hs_cont()
  a <- .resid_cor_acov(lavaan::cfa(.model_hs_ord, d, estimator = "MLR"), "data")
  d$x1 <- 100 * d$x1
  b <- .resid_cor_acov(suppressWarnings(lavaan::cfa(.model_hs_ord, d, estimator = "MLR")), "data")
  expect_equal(a$se, b$se, tolerance = 1e-4)
})

# ---- .resid_reference_supported() --------------------------------------------

test_that("supported models are accepted", {
  skip_on_cran()
  expect_true(.resid_reference_supported(rr_fit("ml"), "data"))
  expect_invisible(.resid_reference_supported(rr_fit("ml"), "model"))
  expect_true(.resid_reference_supported(rr_fit("mlr"), "model"))
  expect_true(.resid_reference_supported(rr_fit("fiml"), "data"))
  expect_true(.resid_reference_supported(rr_fit("mg"), "model"))
  expect_true(.resid_reference_supported(rr_fit("mixed"), "data"))
  expect_true(.resid_reference_supported(rr_fit("ord")))
  # no test statistic requested
  expect_true(.resid_reference_supported(.fit_hs_cont(se = "none", test = "none"), "data"))
  for (nm in c("ml", "mlr", "fiml", "ord")) {
    expect_true(.resid_reference_supported(rr_fit(nm), "data", "observed"))
  }
})

test_that("the degrees of freedom are those of lavaan", {
  for (nm in c("ml", "fiml", "mg", "rescov", "mixed", "ord")) {
    expect_equal(.resid_ref_parts(rr_fit(nm))$df,
                 unname(lavaan::fitMeasures(rr_fit(nm), "df")), info = nm)
  }
  # the moments of fixed covariates do not count
  for (est in c("ML", "WLS")) {
    fit <- .fit_hs_cont(.rr_x, estimator = est, fixed.x = TRUE)
    expect_equal(.resid_ref_parts(fit)$df, unname(lavaan::fitMeasures(fit, "df")), info = est)
  }
})

test_that("unsupported estimators and options are rejected", {
  skip_on_cran()
  rejects <- function(fit, pattern, gamma = c("data", "model")) {
    for (g in gamma) expect_error(.resid_reference_supported(fit, g), pattern)
  }
  hs  <- .hs_cont()
  ord <- paste0("x", 1:9)

  expect_error(.resid_reference_supported(lm(x1 ~ x2, hs)), "must be a fitted lavaan")
  rejects(.fit_hs_cont(estimator = "GLS"), "estimator \"GLS\"")
  rejects(suppressWarnings(.fit_hs_cont(estimator = "DLS")), "estimator \"DLS\"")
  rejects(.fit_hs_cont(estimator = "MLF"), "first.order information")
  rejects(.fit_hs_cont(h1.information = "unstructured"), "h1.information")
  boot <- withr::with_seed(1, suppressWarnings(.fit_hs_cont(se = "bootstrap", bootstrap = 5)))
  rejects(boot, "se = \"bootstrap\"")
  rejects(suppressWarnings(lavaan::cfa("f =~ x1 + x2 + x3 + x4", .hs_ord(), estimator = "PML",
                                       ordered = ord[1:4])), "estimator \"PML\"")
  rejects(suppressWarnings(lavaan::cfa("f =~ x4 + x5 + x6", .hs_ord(), estimator = "MML",
                                       ordered = ord[4:6], integration.ngh = 9)),
          "estimator \"MML\"")

  # missing data
  rejects(suppressWarnings(.fit_hs_cont(missing = "two.stage", n_miss = 30)),
          "se = \"two.stage\"")
  rejects(.fit_hs_cont(missing = "pairwise", n_miss = 30), "missing = \"pairwise\"")
  rejects(suppressWarnings(.fit_hs_cont(missing = "available.cases", n_miss = 30)),
          "missing = \"available.cases\"")
  # robust FIML with the expected information: lavaan's standard errors have another Gamma
  rejects(.fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30, information = "expected"),
          "information = \"expected\" and robust standard errors to data with missing values")
  for (fit in list(
    .fit_hs_cont(estimator = "MLR", missing = "ml", information = "expected"),
    .fit_hs_cont(missing = "ml", n_miss = 30, information = "expected")
  )) {
    expect_s3_class(no_mcar(.hopper_reference(fit, n_draws = 100, seed = 1)), "tbl_df")
  }
})

test_that("models that did not converge and multilevel models are rejected", {
  skip_on_cran()
  fit <- suppressWarnings(.fit_hs_cont(control = list(iter.max = 2)))
  expect_false(lavaan::lavInspect(fit, "converged"))
  expect_error(.resid_reference_supported(fit), "did not converge")
  fit <- suppressWarnings(lavaan::sem(
    "level: 1\n fw =~ y1 + y2 + y3\n level: 2\n fb =~ y1 + y2 + y3",
    lavaan::Demo.twolevel, cluster = "cluster"
  ))
  expect_error(.resid_reference_supported(fit), "Multilevel models not supported")
})

test_that("unsupported models are rejected", {
  skip_on_cran()
  rejects <- function(fit, pattern, gamma = c("data", "model")) {
    for (g in gamma) expect_error(.resid_reference_supported(fit, g), pattern)
  }
  hs  <- .hs_cont()
  ord <- paste0("x", 1:9)

  # exogenous covariates
  rejects(lavaan::sem(.rr_x, hs, conditional.x = TRUE), "conditional.x = TRUE")
  fit <- suppressWarnings(lavaan::sem(.rr_x, .hs_ord(), ordered = ord, conditional.x = FALSE,
                                      fixed.x = TRUE))
  rejects(fit, "categorical indicators and fixed")
  # why: the residual is exactly zero, but lavaan's standard error is not
  r <- resid_cor(fit)
  r <- r[r$pair == "ageyr-sex", ]
  expect_equal(r$cor, 0)
  expect_gt(r$se, 0.01)

  # constraints
  m <- "visual =~ x1 + a*x2 + e*x3\n textual =~ x4 + x5 + x6\n"
  rejects(lavaan::cfa(paste(m, "a > e"), hs), "inequality constraints")
  rejects(lavaan::cfa(paste(m, "a > 0.1"), hs), "inequality constraints")
  rejects(.fit_hs_cont(bounds = "standard"), "bounds")

  # other model types
  rejects(suppressWarnings(lavaan::efa(hs[ord], nfactors = 2, output = "lavaan")), "exploratory")
  rejects(lavaan::sem("C <~ x1 + x2 + x3\n f =~ x4 + x5 + x6\n f ~ C", hs), "composites")
  rejects(.fit_hs_cont(correlation = TRUE), "correlation structures")
  rejects(.fit_hs_cont(group = "school", group.w.free = TRUE), "free group weights")
  rejects(lavaan::sam(paste(.model_hs_ord, "\n speed ~ visual"), hs, sam.method = "global"),
          "sam\\(\\)")

  # weights and clusters
  withr::with_seed(1, {
    hs$w  <- stats::runif(nrow(hs), 0.5, 2)
    hs$cl <- sample(rep(1:43, 7))
  })
  rejects(lavaan::cfa(.model_hs_ord, hs, sampling.weights = "w"), "sampling weights", "model")
  rejects(lavaan::cfa(.model_hs_ord, hs, cluster = "cl"), "clustered data", "model")
  hs$x1[1:20] <- NA
  rejects(lavaan::cfa(.model_hs_ord, hs, cluster = "cl", missing = "ml"),
          "clustered data with missing values")

  # nothing to test, or not identified
  rejects(.fit_cont(), "zero degrees of freedom")
  rejects(.fit_ord(), "zero degrees of freedom", "data")
  rejects(suppressWarnings(lavaan::cfa("f =~ x1 + x2", hs)), "not identified")
})

test_that("each reference is rejected where it does not exist", {
  s   <- stats::cov(.hs_cont()[paste0("x", 1:9)])
  fit <- lavaan::cfa(.model_hs_ord, sample.cov = s, sample.nobs = 301)
  expect_error(.resid_reference_supported(fit, "data"),
               "raw data, and the model was fitted to summary statistics\\.$")
  expect_true(.resid_reference_supported(fit, "model"))
  expect_error(.resid_reference_supported(rr_fit("ord"), "model"), "categorical indicators")
  expect_error(.resid_reference_supported(rr_fit("mixed"), "model"), "categorical indicators")
  expect_error(.resid_reference_supported(.fit_hs_cont(estimator = "ULSMV"), "model"),
               "normal theory.*ULS")
})

test_that("blavaan fits are rejected", {
  env <- environment()
  suppressMessages(methods::setClass("blavaan", contains = "lavaan", where = env))
  fit <- suppressWarnings(methods::new("blavaan", rr_fit("ml")))
  expect_error(.resid_reference_supported(fit), "blavaan")
})

test_that("a missing item of lavTech() is reported with lavaan's message", {
  expect_error(.resid_ref_tech(rr_fit("ml"), "no.such.item"),
               "`no.such.item` from lavaan::lavTech\\(\\).*unknown.*no.such.item")
})

# ---- .resid_acov_check() -----------------------------------------------------

test_that("the guard passes for all references, whatever lavaan's default is", {
  skip_on_cran()
  check <- function(nm, gamma, information) {
    fit <- rr_fit(nm)
    .resid_acov_check(.resid_cor_acov(fit, gamma, information), fit, resid_cor(fit), gamma,
                      information)
  }
  for (nm in c("ml",                       # lavaan: normal theory
               "mlr",                      # lavaan: robust
               "fiml", "mg")) {
    expect_true(check(nm, "data", "expected"))
    expect_true(check(nm, "data", "observed"))
    expect_true(check(nm, "model", "expected"))
  }
  for (nm in c("ord", "rescov")) {        # rescov: pairs without sampling variance
    expect_true(check(nm, "data", "expected"))
    expect_true(check(nm, "data", "observed"))
  }
})

test_that("`compare = FALSE` checks the structure only and needs no standard errors", {
  skip_on_cran()
  # the combination that is compared with lavaan as a whole
  gamma       <- c(ml = "model", mlr = "data")
  information <- c(ml = "expected", mlr = "observed")
  for (nm in names(gamma)) {
    fit <- rr_fit(nm)
    a   <- .resid_cor_acov(fit, gamma[[nm]], information[[nm]])
    r   <- resid_cor(fit)[c("pair", "cor")]
    bad <- utils::modifyList(a, list(B = 1.01 * a$B, se = 1.01 * a$se))
    check <- function(acov, resid, ...) {
      rlang::catch_cnd(.resid_acov_check(acov, fit, resid, gamma[[nm]], information[[nm]], ...),
                       "error")
    }
    expect_null(check(bad, r, compare = FALSE))
    # the class tells a failed comparison from a failed check of the structure
    expect_s3_class(check(bad, resid_cor(fit)), "lavdiag_comparison_error")
    for (compare in c(TRUE, FALSE)) {
      e <- check(utils::modifyList(a, list(se = 1.01 * a$se)), r, compare = compare)
      expect_match(conditionMessage(e), "not positive semidefinite")
      expect_false(inherits(e, "lavdiag_comparison_error"))
    }
  }
  # an error in the computation of what is compared counts as a failed comparison
  a <- .resid_cor_acov(fit, "data", "expected")
  local_mocked_bindings(.resid_cor_acov = function(...) stop("singular"))
  e <- rlang::catch_cnd(.resid_acov_check(a, fit, resid_cor(fit), "data", "expected"), "error")
  expect_identical(conditionMessage(e), "singular")
  expect_s3_class(e, "lavdiag_comparison_error")
})

test_that("the guard fails for a corrupted covariance matrix", {
  fit <- rr_fit("mlr")
  r   <- resid_cor(fit)
  a   <- .resid_cor_acov(fit, "data", "observed")
  check <- function(...) {
    .resid_acov_check(utils::modifyList(a, list(...)), fit, r, "data", "observed")
  }
  expect_true(check())
  # internally consistent, but 1 percent too large
  expect_error(check(B = 1.01 * a$B, se = 1.01 * a$se),
               "differ from those of lavaan.*lavaan version .* is not supported")
  # standard errors that do not belong to B
  expect_error(check(se = 1.01 * a$se), "not positive semidefinite")
  # two pairs exchanged
  p <- a$pairs
  p[c(1, 2), c("v1", "v2", "pair")] <- p[c(2, 1), c("v1", "v2", "pair")]
  expect_error(check(pairs = p), "differ")
  # unknown pair, duplicated pair, missing pair
  p <- a$pairs
  p$pair[1] <- "x1-z9"
  expect_error(check(pairs = p), "do not match those of resid_cor")
  p$pair[1] <- p$pair[2]
  expect_error(check(pairs = p), "do not match those of resid_cor")
  expect_error(.resid_acov_check(a, fit, r[-1, ], "data", "observed"),
               "do not match those of resid_cor")
  # invalid values and dimensions, wrong kind of reference
  expect_error(check(se = replace(a$se, 1, NA)), "invalid values")
  expect_error(check(se = replace(a$se, 1, -0.1)), "invalid values")
  expect_error(check(B = a$B[, -1]), "dimensions")
  expect_error(.resid_acov_check(a, fit, r, "model", "observed"), "another kind of reference")
  expect_error(.resid_acov_check(a, fit, r, "data", "expected"), "another kind of reference")
  # a residual that should be zero but is not
  a0 <- .resid_cor_acov(rr_fit("rescov"), "data")
  r0 <- resid_cor(rr_fit("rescov"))
  r0$cor[r0$pair == a0$pairs$pair[a0$se == 0][1]] <- 0.01
  expect_error(.resid_acov_check(a0, rr_fit("rescov"), r0, "data", "expected"),
               "asymptotic variance is zero")

  # ML with se = "standard": the comparison with h1_acov = "structured"
  fit <- rr_fit("ml")
  a   <- .resid_cor_acov(fit, "model")
  a$B  <- 1.01 * a$B
  a$se <- 1.01 * a$se
  expect_error(.resid_acov_check(a, fit, resid_cor(fit), "model", "expected"), "differ")
})

test_that("only the structure is checked above the size limit", {
  fit <- rr_fit("ml")
  a   <- .resid_cor_acov(fit, "model")
  bad <- utils::modifyList(a, list(B = 1.01 * a$B, se = 1.01 * a$se))
  local_mocked_bindings(.resid_ref_max_moments = 44L)
  expect_true(.resid_acov_check(bad, fit, resid_cor(fit), "model", "expected"))
  local_mocked_bindings(.resid_ref_max_moments = 45L)
  expect_error(.resid_acov_check(bad, fit, resid_cor(fit), "model", "expected"), "differ")
  # robust standard errors of lavaan are compared at any size
  fit <- rr_fit("mlr")
  a   <- .resid_cor_acov(fit, "data", "observed")
  bad <- utils::modifyList(a, list(B = 1.01 * a$B, se = 1.01 * a$se))
  local_mocked_bindings(.resid_ref_max_moments = 1L)
  expect_error(.resid_acov_check(bad, fit, resid_cor(fit), "data", "observed"), "differ")
})

test_that("normal theory works where the observed information gives an indefinite matrix", {
  skip_on_cran()
  strong <- c("loadings", "intercepts")
  # largest negative part of V, relative to the largest variance
  indefinite <- function(a) max(abs(rowSums(a$B^2) - a$se^2)) / max(a$se^2)
  # models that fit poorly
  for (fit in list(
    .fit_hs_cont(estimator = "MLR", orthogonal = TRUE),
    .fit_hs_cont(estimator = "MLR", group = "school", group.equal = strong),
    .fit_hs_cont(information = "observed", orthogonal = TRUE),
    .fit_hs_cont(missing = "ml", n_miss = 15, group = "school", group.equal = strong)
  )) {
    expect_gt(indefinite(.resid_cor_acov(fit, "model", "observed")), 1e-3)
    expect_lt(indefinite(.resid_cor_acov(fit, "model", "expected")), 1e-10)
    for (ref in c("normal", "robust")) {
      expect_s3_class(no_mcar(.hopper_reference(fit, reference = ref, n_draws = 100, seed = 1)),
                      "tbl_df")
    }
    expect_s3_class(.hopper_reference(fit, n_draws = 100, seed = 1, information = "observed"),
                    "tbl_df")
  }
  # negative variances in the comparison with lavaan, which reports NA for them
  fit <- .fit_hs_cont(information = "observed", orthogonal = TRUE)
  a   <- .resid_cor_acov(fit, "model", "observed")
  lav <- rr_lav_se(fit, a$pairs, h1_acov = "structured")
  expect_gt(sum(is.na(lav)), 0)
  expect_identical(a$se == 0, is.na(lav))
  expect_equal(a$se[!is.na(lav)], lav[!is.na(lav)], tolerance = 1e-8)
})

test_that("the guard verifies the shared computation for fits with observed information", {
  skip_on_cran()
  # an error in a part that all references share
  parts <- .resid_ref_parts
  fit   <- rr_fit("fiml")
  expect_s3_class(no_mcar(.hopper_reference(fit, reference = "normal", n_draws = 100, seed = 1)),
                  "tbl_df")
  local_mocked_bindings(.resid_ref_parts = function(...) {
    x <- parts(...)
    x$n_g <- 1.01 * x$n_g
    x
  })
  for (ref in c("normal", "robust")) {
    expect_error(.resid_ref_observed(fit, ref), "standard errors differ")
    expect_error(.resid_ref_observed(rr_fit("mlr"), ref), "standard errors differ")
  }
  expect_error(.resid_ref_observed(rr_fit("mlr"), "robust", "observed"), "standard errors differ")
  # the engine reports it
  expect_error(.hopper_reference(fit, n_draws = 100), "standard errors differ")
})

test_that("residuals that are not zero but have no variance are an error", {
  skip_on_cran()
  # FIML and uncorrelated factors: with the expected information the residuals
  # within a factor of three indicators have no variance, but they are zero only for
  # complete data
  fit <- .fit_hs_cont(missing = "ml", n_miss = 30, orthogonal = TRUE)
  advice <- "Use `hopper_plot\\(fit, reference = \"robust\", information = \"observed\"\\)`"
  for (ref in c("robust", "normal")) {
    expect_error(.hopper_reference(fit, reference = ref, n_draws = 100),
                 paste0("variance is zero.*", advice))
  }
  expect_s3_class(.hopper_reference(fit, n_draws = 100, seed = 1, information = "observed"),
                  "tbl_df")
  fit <- .fit_hs_cont(orthogonal = TRUE)
  for (ref in c("normal", "robust")) {
    x <- .hopper_reference(fit, n_max = 36, reference = ref, n_draws = 100, seed = 1)
    expect_equal(sum(x$simultaneous == 0), 9)
  }
})

# ---- .resid_ref_observed(): choice of the information ------------------------

test_that("normal theory with the observed information is an error", {
  pattern <- "`information = \"observed\"` is not available with `reference = \"normal\"`"
  expect_error(.resid_ref_observed(rr_fit("ml"), "normal", "observed"), pattern)
  expect_error(.hopper_reference(rr_fit("mlr"), reference = "normal", information = "observed"),
               pattern)
  # before the slow part
  local_mocked_bindings(.resid_reference_supported = function(...) stop("slow part"))
  expect_error(.resid_ref_observed(rr_fit("ml"), "normal", "observed"), pattern)
})

test_that("missing values are recognized", {
  expect_true(.resid_ref_incomplete(rr_fit("fiml")))
  for (nm in c("ml", "mlr", "mg", "ord")) expect_false(.resid_ref_incomplete(rr_fit(nm)))
  expect_false(.resid_ref_incomplete(.fit_hs_cont(missing = "ml")))
  expect_false(.resid_ref_incomplete(.fit_hs_cont(n_miss = 5)))      # listwise deletion
  skip_on_cran()
  cfa <- function(d, ...) suppressWarnings(lavaan::cfa(.model_hs_ord, d, missing = "ml", ...))
  # one value in one of two groups
  d <- .hs_cont()
  d$x1[1] <- NA
  expect_true(.resid_ref_incomplete(cfa(d, group = "school")))
  # cases without any value are left out by lavaan and change nothing
  d <- .hs_cont()
  d[1:5, paste0("x", 1:9)] <- NA
  expect_false(.resid_ref_incomplete(cfa(d)))
  expect_equal(.resid_cor_acov(cfa(d))$se, .resid_cor_acov(cfa(d[-(1:5), ]))$se)
})

test_that("the expected information with missing values gives one warning about MCAR", {
  skip_on_cran()
  # the classes and messages of all warnings of one call
  warnings_of <- function(...) {
    w <- list()
    withCallingHandlers(
      .hopper_reference(..., n_draws = 20, seed = 1),
      warning = function(cnd) {
        w[[length(w) + 1L]] <<- cnd
        invokeRestart("muffleWarning")
      }
    )
    w
  }
  w <- warnings_of(rr_fit("fiml"))
  expect_length(w, 1)
  expect_s3_class(w[[1]], "lavdiag_mcar_warning")
  expect_match(conditionMessage(w[[1]]), "missing completely at random \\(MCAR")
  expect_match(conditionMessage(w[[1]]), "more often than the nominal level")
  expect_match(conditionMessage(w[[1]]), "Compare the result with `information = \"observed\"`.",
               fixed = TRUE)
  w <- warnings_of(rr_fit("fiml"), reference = "normal")
  expect_length(w, 1)
  expect_s3_class(w[[1]], "lavdiag_mcar_warning")
  expect_match(conditionMessage(w[[1]]),
               "with `reference = \"robust\", information = \"observed\"`.", fixed = TRUE)

  expect_length(warnings_of(rr_fit("fiml"), information = "observed"), 0)
  for (ref in c("robust", "normal")) {
    expect_length(warnings_of(rr_fit("mlr"), reference = ref), 0)
    expect_length(warnings_of(.fit_hs_cont(missing = "ml"), reference = ref), 0)
  }
  # least squares: no information matrix
  d <- .hs_ord()
  d$x1[1:20] <- NA
  fit <- lavaan::cfa(.model_hs_ord, d, ordered = paste0("x", 1:9), missing = "pairwise")
  expect_length(warnings_of(fit), 0)
})

# ---- .resid_reference_curves() -----------------------------------------------

test_that(".resid_reference_curves() returns ordered absolute values by group", {
  B <- withr::with_seed(1, matrix(stats::rnorm(7 * 3), 7))
  pairs <- tibble::tibble(group = rep(c("b", "a"), c(5, 2)))   # order of the fit
  x <- withr::with_seed(2, .resid_reference_curves(B, pairs, n_draws = 23, n_max = 3, chunk = 10L))
  expect_named(x, c("curves", "index"))
  expect_equal(dim(x$curves), c(23, 5))
  expect_identical(x$index, tibble::tibble(group = rep(c("b", "a"), c(3, 2)), rank = c(1:3, 1:2)))
  expect_true(all(x$curves[, 1:2] >= x$curves[, 2:3]))
  expect_true(all(x$curves[, 4] >= x$curves[, 5]))

  # the same draws, written out
  y <- withr::with_seed(2, {
    z <- lapply(c(10, 10, 3), function(n) matrix(stats::rnorm(n * 3), n))
    abs(do.call(rbind, z) %*% t(B))
  })
  expect_equal(x$curves[, 1:3], t(apply(y[, 1:5], 1, sort, decreasing = TRUE))[, 1:3])
  expect_equal(x$curves[, 4:5], t(apply(y[, 6:7], 1, sort, decreasing = TRUE)))

  one <- .resid_reference_curves(B, pairs, n_draws = 1, n_max = 1)
  expect_equal(dim(one$curves), c(1, 2))
})

test_that("the simulated curves have the variances of V", {
  a <- .resid_cor_acov(rr_fit("mg"), "data")
  n <- 4000
  x <- withr::with_seed(1, .resid_reference_curves(a$B, a$pairs, n, n_max = 100))
  expect_equal(dim(x$curves), c(n, 72))
  # sorting does not change the sum of squares: its mean is the trace of V
  for (g in unique(a$pairs$group)) {
    ss <- rowSums(x$curves[, x$index$group == g]^2)
    expect_lt(abs(mean(ss) - sum(a$se[a$pairs$group == g]^2)), 4 * stats::sd(ss) / sqrt(n))
  }
  # a group with one pair: |N(0, se^2)|
  b <- withr::with_seed(1, .resid_reference_curves(
    a$B[c(1, 40), ], tibble::tibble(group = c("a", "b")), n, n_max = 5
  ))
  # relative standard error of a variance: sqrt(2 / n)
  expect_equal(colMeans(b$curves^2), a$se[c(1, 40)]^2, tolerance = 4 * sqrt(2 / n))
})

# ---- .global_envelope() ------------------------------------------------------

# Myllymaki & Mrkvicka (2024), Definition 2.1 and Appendix A.1-A.2, Eq. 7-10,
# written out without any shortcut
naive_envelope <- function(obs, sim, level, alternative) {
  x <- rbind(obs, sim)
  s <- nrow(x)
  d <- ncol(x)
  R <- matrix(0, s, d)
  for (k in seq_len(d)) for (i in seq_len(s)) {
    r <- sum(x[, k] < x[i, k]) + (sum(x[, k] == x[i, k]) + 1) / 2
    R[i, k] <- if (alternative == "greater") s + 1 - r else min(r, s + 1 - r)
  }
  R <- lapply(seq_len(s), function(i) sort(R[i, ]))
  before <- function(a, b) {
    k <- which(a != b)
    length(k) > 0 && a[k[1]] < b[k[1]]
  }
  E <- vapply(R, function(a) sum(vapply(R, before, NA, b = a)), 0) / s
  few <- vapply(E, function(e) sum(E < e) <= (1 - level) * s + 1e-8, NA)
  I <- E >= max(E[few])
  list(
    p_value   = mean(E <= E[1]),
    lower     = if (alternative == "greater") rep(-Inf, d) else apply(x[I, , drop = FALSE], 2, min),
    upper     = apply(x[I, , drop = FALSE], 2, max),
    n_outside = sum(!I)
  )
}

test_that(".global_envelope() agrees with a direct implementation of the definition", {
  withr::local_seed(1)
  for (i in 1:40) {
    d     <- sample(c(1, 2, 5), 1)
    n     <- sample(20:50, 1)
    level <- sample(c(0.95, 0.9, 0.8), 1)
    # correlated columns; every other data set has many ties
    x <- matrix(stats::rnorm((n + 1) * d), n + 1) + stats::rnorm(n + 1)
    if (i %% 2 == 0) x <- round(x)
    x[1, ] <- x[1, ] + sample(0:2, 1)
    for (alt in c("greater", "two.sided")) {
      env <- .global_envelope(x[1, ], x[-1, , drop = FALSE], level, alt)
      expect_equal(env, naive_envelope(x[1, ], x[-1, , drop = FALSE], level, alt),
                   ignore_attr = TRUE)
      # intrinsic graphical interpretation (no ties)
      if (i %% 2 == 1) {
        outside <- any(x[1, ] > env$upper | x[1, ] < env$lower)
        expect_equal(outside, env$p_value * (n + 1) <= (1 - level) * (n + 1) + 1e-8)
      }
    }
  }
})

test_that("the global envelope test is exact", {
  skip_on_cran()
  # s = 200, alpha s = 10. The observed curve is one more draw from the same
  # distribution, so that P(p <= 0.05) = 0.05; 3 binomial standard errors for
  # 1000 repetitions are 0.021.
  withr::local_seed(2)
  p <- replicate(1000, {
    x <- abs(matrix(stats::rnorm(200 * 6), 200) + stats::rnorm(200))
    x[] <- x[order(row(x), -x)]
    x <- matrix(x, 200, byrow = TRUE)
    c(.global_envelope(x[1, ], x[-1, ], 0.95, "greater")$p_value,
      .global_envelope(x[1, ], x[-1, ], 0.95, "two.sided")$p_value)
  })
  expect_lt(max(abs(rowMeans(p <= 0.05) - 0.05)), 3 * sqrt(0.05 * 0.95 / 1000))
})

test_that(".global_envelope() for one point is the usual Monte Carlo test", {
  sim <- matrix(withr::with_seed(3, stats::rnorm(999)))
  for (obs in c(-1, 1.5, 3)) {
    env <- .global_envelope(obs, sim, 0.95)
    expect_equal(env$p_value, (1 + sum(sim >= obs)) / 1000)
    expect_equal(env$lower, -Inf)
  }
  expect_equal(.global_envelope(3, sim, 0.95)$upper, sort(sim)[950])
  expect_equal(.global_envelope(3, sim, 0.95)$n_outside, 50)
})

test_that("the envelope leaves out the full share alpha despite rounding", {
  # 1 - 0.9 < 0.1 in floating point arithmetic
  sim <- matrix(withr::with_seed(3, stats::rnorm(999)))
  expect_equal(.global_envelope(0, sim, 0.9)$n_outside, 100)
})

test_that(".global_envelope() rejects too few curves and invalid input", {
  sim <- matrix(withr::with_seed(3, stats::rnorm(36)), 18)
  expect_error(.global_envelope(c(0, 0), sim, 0.95), "Increase `n_draws` to at least 19")
  expect_equal(.global_envelope(c(9, 9), rbind(sim, 0), 0.95)$p_value, 0.05)
  expect_error(.global_envelope(0, sim), "one column per value")
  expect_error(.global_envelope(c(0, NA), sim, 0.8), "finite")
})

# ---- .hopper_reference() -----------------------------------------------------

test_that(".hopper_reference() returns one row per rank with the observed residuals", {
  fit <- rr_fit("ml")
  x <- .hopper_reference(fit, n_draws = 1000, seed = 1)
  expect_s3_class(x, "tbl_df")
  expect_named(x, c("group", "rank", "pair", "cor", "abs_cor", "median", "pointwise",
                    "simultaneous", "p_value", "p_largest"))
  expect_type(x$group, "character")
  expect_type(x$rank, "integer")
  expect_type(x$pair, "character")
  for (v in names(x)[4:10]) expect_type(x[[v]], "double")
  expect_identical(x$group, rep("1", 15))
  expect_identical(x$rank, 1:15)
  r <- resid_cor(fit)[1:15, ]
  expect_identical(x$pair, r$pair)
  expect_identical(x$cor, r$cor)
  expect_identical(x$abs_cor, r$abs_cor)
  # `p_largest`: the usual Monte Carlo test of the largest residual, for every `n_max`
  a <- .resid_cor_acov(fit, "data")
  s <- withr::with_seed(1, .resid_reference_curves(a$B, a$pairs, 1000, 1))$curves
  expect_equal(x$p_largest, rep((1 + sum(s >= x$abs_cor[1])) / 1001, 15))
  # It is not `p_value`. Checked with a model that fits: with this one both are close to
  # 1 / 1001, and rounding in the BLAS library, which can change the draws, can make them equal
  m <- .hopper_reference(rr_fit("mixed"), n_draws = 1000, seed = 1)
  expect_gt(abs(m$p_largest[1] - m$p_value[1]), 0.2)
  y <- .hopper_reference(fit, n_max = 1, n_draws = 1000, seed = 1)
  expect_identical(c(y$p_value, y$p_largest), x$p_largest[1:2])
})

test_that(".hopper_reference() summarizes the simulated curves", {
  fit <- rr_fit("mg")
  x <- .hopper_reference(fit, n_max = 4, level = 0.9, n_draws = 500, seed = 11)
  a <- .resid_cor_acov(fit, "data")
  s <- withr::with_seed(11, .resid_reference_curves(a$B, a$pairs, 500, 4))
  expect_identical(x[c("group", "rank")], s$index)
  expect_equal(x$median, apply(s$curves, 2, stats::median))
  expect_equal(x$pointwise, apply(s$curves, 2, function(v) sort(v)[450]))
  env <- .global_envelope(x$abs_cor, s$curves, 0.9)
  expect_equal(x$simultaneous, env$upper)
  expect_equal(x$p_value, rep(env$p_value, 8))
  # one joint test of the largest residual of each group, as with `n_max = 1`
  env <- .global_envelope(x$abs_cor[c(1, 5)], s$curves[, c(1, 5)], 0.9)
  expect_equal(x$p_largest, rep(env$p_value, 8))
  expect_false(x$p_largest[1] == x$p_value[1])
  expect_identical(.hopper_reference(fit, n_max = 1, n_draws = 500, seed = 11)$p_value,
                   x$p_largest[1:2])
  # observed values by group, groups in the order of the fit
  expect_identical(x$group, rep(c("Pasteur", "Grant-White"), each = 4))
  r <- resid_cor(fit)
  for (g in unique(x$group)) {
    expect_identical(x$pair[x$group == g], r$pair[r$group == g][1:4])
    expect_identical(x$cor[x$group == g], r$cor[r$group == g][1:4])
  }
})

test_that("limits, p-value and observed curve are consistent", {
  skip_on_cran()
  check <- function(fit, reference = "robust", level = 0.95, ...) {
    x <- no_mcar(.hopper_reference(fit, reference = reference, level = level, n_draws = 2000,
                                   seed = 1, ...))
    expect_true(all(x$simultaneous >= x$pointwise))
    expect_true(all(x$pointwise >= x$median))
    expect_length(unique(x$p_value), 1)
    expect_true(x$p_value[1] > 0 && x$p_value[1] <= 1)
    expect_equal(any(x$abs_cor > x$simultaneous), x$p_value[1] <= 1 - level)
    invisible(x)
  }
  for (nm in c("ml", "mlr", "fiml", "mg")) {
    check(rr_fit(nm), "robust")
    check(rr_fit(nm), "robust", information = "observed")
    check(rr_fit(nm), "normal")
  }
  for (nm in c("ord", "mixed", "rescov")) {
    check(rr_fit(nm))
    check(rr_fit(nm), level = 0.8)
  }
  expect_equal(nrow(check(rr_fit("mixed"), n_max = 1)), 1)
  # more ranks than pairs
  expect_equal(nrow(check(rr_fit("mixed"), n_max = 100)), 15)
  expect_equal(nrow(check(rr_fit("mg"), n_max = 100)), 72)
})

test_that("with one dimension the simultaneous limit is the pointwise one", {
  # One value: both limits are order statistics of the simulated values, the
  # simultaneous one also counts the observed value. They are the same unless
  # alpha * (n_draws + 1) is a whole number (n_draws = 999), where the
  # simultaneous limit is one order statistic lower.
  lim <- function(n_draws) .hopper_reference(rr_fit("mixed"), n_max = 1, n_draws = n_draws, seed = 1)
  a <- .resid_cor_acov(rr_fit("mixed"), "data")
  x <- lim(1000)
  expect_gt(x$p_value, 0.05)
  expect_identical(x$simultaneous, x$pointwise)
  x <- lim(999)
  s <- sort(withr::with_seed(1, .resid_reference_curves(a$B, a$pairs, 999, 1))$curves)
  expect_identical(c(x$simultaneous, x$pointwise), s[949:950])
})

test_that("residual correlations without sampling variance do not count", {
  # DWLS with r1 ~~ r2: the residuals of r1-r2 and r3-r4 are zero up to the
  # precision of the optimizer. They must not exceed the simulated zeros.
  fit <- rr_fit("rescov")
  x <- .hopper_reference(fit, n_draws = 1000, seed = 1)
  expect_setequal(x$pair[5:6], c("r1-r2", "r3-r4"))
  expect_identical(x$abs_cor[5:6], c(0, 0))
  expect_identical(x$simultaneous[5:6], c(0, 0))
  r <- resid_cor(fit)
  expect_lt(max(abs(x$cor - r$cor[match(x$pair, r$pair)])), 1e-6)
  # and the p-value is that of the other pairs
  expect_equal(x$p_value[1], .hopper_reference(fit, n_max = 4, n_draws = 1000, seed = 1)$p_value[1])
})

test_that("a misspecified model gives a small p-value", {
  # items r1 and r2 with a residual correlation of 0.5, omitted from the model
  wrong <- lavaan::cfa("F =~ r1 + r2 + r3 + r4", .make_rescov_data(), ordered = paste0("r", 1:4),
                       estimator = "WLSMV")
  expect_lt(.hopper_reference(wrong, n_draws = 1000, seed = 1)$p_value[1], 0.01)
  expect_gt(.hopper_reference(rr_fit("rescov"), n_draws = 1000, seed = 1)$p_value[1], 0.05)
  # the three-factor model for the Holzinger-Swineford data fits poorly
  # (chi-square 85.3, df = 24)
  for (ref in c("robust", "normal")) {
    x <- .hopper_reference(rr_fit("ml"), reference = ref, n_draws = 1000, seed = 1)
    expect_lt(x$p_value[1], 0.01)
  }
})

test_that("`seed` makes the result reproducible and leaves the session's RNG alone", {
  skip_on_cran()
  fit <- rr_fit("mixed")
  withr::local_seed(5)
  before <- .Random.seed
  a <- .hopper_reference(fit, n_draws = 200, seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(.hopper_reference(fit, n_draws = 200, seed = 1), a)
  expect_false(identical(.hopper_reference(fit, n_draws = 200, seed = 2)$median, a$median))
  # without a seed, the generator of the session is used and advanced
  b <- .hopper_reference(fit, n_draws = 200)
  expect_false(identical(.Random.seed, before))
  c <- .hopper_reference(fit, n_draws = 200)
  expect_false(identical(b$median, c$median))
  set.seed(5)
  expect_identical(.hopper_reference(fit, n_draws = 200), b)
})

test_that(".hopper_reference() validates its arguments", {
  fit <- rr_fit("mixed")
  for (bad in list(0, 1.5, NA, "3", c(1, 2), Inf)) {
    expect_error(.hopper_reference(fit, n_max = bad), "`n_max` must be")
    expect_error(.hopper_reference(fit, n_draws = bad), "`n_draws` must be")
  }
  for (bad in list(0, 1, 95, NA_real_, "a", c(0.9, 0.95))) {
    expect_error(.hopper_reference(fit, level = bad), "`level` must be")
  }
  for (bad in list(1.5, "a", c(1, 2), NA_real_)) {
    expect_error(.hopper_reference(fit, seed = bad), "`seed` must be")
  }
  expect_error(.hopper_reference(fit, reference = "bootstrap"), "should be one of")
  expect_error(.hopper_reference(fit, information = "default"), "should be one of")
  expect_error(.hopper_reference(fit, n_draws = 10), "at least 19")
  expect_error(.hopper_reference(fit, reference = "normal"), "categorical indicators")
  expect_error(.hopper_reference(.fit_cont()), "zero degrees of freedom")
  # the model restricts the means only
  only_means <- suppressWarnings(
    .fit_hs_cont("f =~ x1 + x2 + x3\n x1 ~ m*1\n x2 ~ m*1", meanstructure = TRUE)
  )
  expect_error(.hopper_reference(only_means, reference = "normal"), "variance of every residual")
})
