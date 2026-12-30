# Fits that several tests need, each computed once
ct_cache <- new.env()
ct_fit <- function(name) {
  if (is.null(ct_cache[[name]])) {
    both <- c("loadings", "intercepts")
    ct_cache[[name]] <- switch(
      name,
      ml     = .fit_hs_cont(group = "school", group.equal = both),
      mlr    = .fit_hs_cont(group = "school", group.equal = both, estimator = "MLR"),
      wlsmv  = .fit_hs_ord(group = "school", group.equal = c("thresholds", "loadings")),
      three  = ct_three(c("a", "b", "c")),
      labels = .fit_hs_cont("visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + x5 + x6")
    )
  }
  ct_cache[[name]]
}

# Three groups in a given order: the first one is the reference
ct_three <- function(labels, model = .model_hs_ord, ...) {
  d <- .hs_cont()
  d$g <- ifelse(d$school == "Pasteur", "a", ifelse(d$sex == 1, "b", "c"))
  lavaan::cfa(model, data = d, group = "g", group.label = labels, group.equal = "loadings", ...)
}

ct_par <- function(x) paste0(x$lhs, x$op, x$rhs)

# With two groups each constraint is a set, so the univariate tests of lavaan are the reference
expect_uni_tests <- function(fit, x2, p) {
  r   <- constraint_tests(fit)
  uni <- lavaan::lavTestScore(fit)$uni
  pt  <- lavaan::parTable(fit)
  k   <- match(ct_par(r), ct_par(pt[match(uni$lhs, pt$plabel), ]))
  expect_identical(sort(k), seq_len(nrow(uni)))
  expect_equal(r$x2, uni[[x2]][k], tolerance = 1e-8)
  expect_equal(r$p_value, uni[[p]][k], tolerance = 1e-8)
  expect_identical(r$df, rep(1L, nrow(r)))
}

# One row of constraint_tests(refit = TRUE) against a model that was fitted on its own
expect_refit <- function(r, fit, released, tolerance = 1e-4, method = "default") {
  lrt <- lavaan::lavTestLRT(fit, released, method = method)
  expect_equal(r$x2_refit, lrt[["Chisq diff"]][2], tolerance = tolerance)
  expect_equal(r$p_refit, lrt[["Pr(>Chisq)"]][2], tolerance = 10 * tolerance)
  expect_equal(as.numeric(r$df), lrt[["Df diff"]][2])
}

# Estimates of parameters, in the order of `par`; those of all groups for each of them
ct_est <- function(fit, par) {
  pt <- lavaan::parTable(fit)
  unlist(lapply(par, function(p) pt$est[ct_par(pt) == p]))
}

test_that("two groups: the tests are those of lavTestScore()", {
  expect_uni_tests(ct_fit("ml"), "X2", "p.value")
  expect_uni_tests(ct_fit("mlr"), "X2.scaled", "p.value.scaled")
  expect_uni_tests(ct_fit("wlsmv"), "X2.scaled", "p.value.scaled")
})

test_that("a joint release: score test of lavTestScore() and test of the refitted model", {
  fit <- ct_fit("ml")
  r <- constraint_tests(fit, free = c("x3 ~ 1", "visual =~ x2"), refit = TRUE)
  expect_named(r, c("release", "groups", "x2", "df", "p_value", "p_adjusted", "est", "epv",
                    "x2_refit", "p_refit", "p_refit_adjusted", "est_refit"))
  expect_identical(r$release, "x3~1 + visual=~x2")
  expect_identical(r$groups, "Pasteur, Grant-White")

  pt <- lavaan::parTable(fit)
  released <- which(pt$lhs[pt$op == "=="] %in% pt$plabel[ct_par(pt) %in% c("x3~1", "visual=~x2")])
  score <- lavaan::lavTestScore(fit, release = released, univariate = FALSE, epc = TRUE)
  expect_identical(r$df, 2L)
  expect_equal(r$x2, score$test$X2, tolerance = 1e-8)
  expect_named(r$epv[[1]], c("x3~1.Pasteur", "x3~1.Grant-White", "visual=~x2.Pasteur",
                             "visual=~x2.Grant-White"))
  par <- c("x3~1", "visual=~x2")
  expect_equal(unname(r$epv[[1]]), unlist(lapply(par, function(p) {
    score$epc$epv[ct_par(score$epc) == p]
  })), tolerance = 1e-8)
  expect_equal(unname(r$est[[1]]), ct_est(fit, par))

  partial <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"), group.partial = par)
  expect_refit(r, fit, partial)
  expect_named(r$est_refit[[1]], names(r$epv[[1]]))
  expect_equal(unname(r$est_refit[[1]]), ct_est(partial, par), tolerance = 1e-4)
})

test_that("the table is a plain tibble in the documented order", {
  skip_on_cran()
  r <- constraint_tests(ct_fit("ml"))
  expect_identical(class(r), c("tbl_df", "tbl", "data.frame"))
  expect_named(r, c("lhs", "op", "rhs", "groups", "x2", "df", "p_value", "p_adjusted", "est", "epv"))
  expect_false(is.unsorted(r$p_value))
  expect_equal(r$p_adjusted, stats::p.adjust(r$p_value, "holm"), tolerance = 1e-12)
  expect_identical(unique(r$groups), "Pasteur, Grant-White")
  pt <- lavaan::parTable(ct_fit("ml"))
  expect_equal(r$est, pt$est[match(ct_par(r), ct_par(pt))])
  # `op` selects the rows before the correction
  loadings <- constraint_tests(ct_fit("ml"), op = "=~", p_adjust = "BH")
  same <- setdiff(names(r), "p_adjusted")
  expect_identical(loadings[same], r[r$op == "=~", same])
  expect_equal(loadings$p_adjusted, stats::p.adjust(loadings$p_value, "BH"), tolerance = 1e-12)
  expect_identical(constraint_tests(ct_fit("ml"), op = "~"), r[0, ])
  # lavaan can store the same constraints without rows in the parameter table
  simple <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"),
                         ceq.simple = TRUE)
  expect_equal(constraint_tests(simple), r, tolerance = 1e-4)
  # refitting adds columns and changes nothing else
  refitted <- constraint_tests(ct_fit("ml"), op = "=~", p_adjust = "BH", refit = TRUE)
  expect_identical(refitted[names(loadings)], loadings)
  expect_equal(refitted$p_refit_adjusted, stats::p.adjust(refitted$p_refit, "BH"), tolerance = 1e-12)
  expect_equal(constraint_tests(simple, op = "=~", p_adjust = "BH", refit = TRUE), refitted,
               tolerance = 1e-3)
})

test_that("`free` names the releases and finds the parameters in the sets", {
  skip_on_cran()
  # a set of two parameters: releasing one is the same as releasing both. A name from the list
  one <- constraint_tests(ct_fit("labels"), free = list(both = c("visual=~x3", "visual =~x2"), "visual=~x2"))
  expect_identical(one$release, c("both", "visual=~x2"))
  expect_identical(one$df, c(1L, 1L))
  expect_equal(one$x2, rep(constraint_tests(ct_fit("labels"))$x2, 2), tolerance = 1e-12)
  # the names of a covariance in either order
  covs <- .fit_hs_cont(group = "school", group.equal = c("loadings", "lv.covariances"))
  r <- constraint_tests(covs, free = list("textual ~~ visual", "visual =~ x3"))
  o <- constraint_tests(covs)
  k <- match(r$release, ct_par(o))
  expect_setequal(r$release, c("visual~~textual", "visual=~x3"))
  expect_identical(r$x2, o$x2[k])
  expect_equal(r$p_adjusted, stats::p.adjust(r$p_value, "holm"), tolerance = 1e-12)
})

test_that("one of three groups is released and the others stay equal", {
  skip_on_cran()
  groups <- c("a", "b", "c")
  free <- tibble::tibble(parameter = "textual =~ x5", group = groups)
  labels <- c(a = "q, p, p", b = "p, q, p", c = "p, p, q")
  check <- function(fit, free, ..., method = "default") {
    r <- constraint_tests(fit, free = free, refit = TRUE)
    r <- r[order(r$groups), ]
    expect_identical(r$release, paste0("textual=~x5.", free$group))
    expect_identical(r$df, rep(1L, nrow(r)))
    for (i in seq_len(nrow(r))) {
      g <- r$groups[i]
      # with the group in the last place, lavaan has a constraint of its own for it
      last <- if (g == "c") fit else ct_three(c(setdiff(groups, g), g), ...)
      pt <- lavaan::parTable(last)
      row <- which(pt$rhs[pt$op == "=="] == pt$plabel[ct_par(pt) == "textual=~x5"][3])
      score <- lavaan::lavTestScore(last, release = row, univariate = FALSE)$test
      expect_equal(r$x2[i], score$X2[min(2, nrow(score))], tolerance = 1e-4)
      own <- ct_three(groups, sub("x5", paste0("c(", labels[[g]], ")*x5"), .model_hs_ord), ...)
      expect_refit(r[i, ], fit, own, tolerance = 1e-3, method = method)
      expect_equal(unname(r$est_refit[[i]]), ct_est(own, "textual=~x5"), tolerance = 1e-3)
      # the other two groups keep one value
      expect_equal(diff(r$epv[[i]][setdiff(groups, g)]), 0, ignore_attr = TRUE, tolerance = 1e-6)
    }
    r
  }
  r <- check(ct_fit("three"), free)
  check(ct_three(groups, estimator = "MLR"), free[1, ], estimator = "MLR", method = "satorra.2000")

  # groups by number; constraints that lavaan stores without rows in the parameter table
  by_number <- constraint_tests(ct_fit("three"), free = transform(free, group = 1:3))
  expect_identical(by_number[order(by_number$groups), ], r[names(by_number)])
  simple <- constraint_tests(ct_three(groups, ceq.simple = TRUE), free = free[1, ], refit = TRUE)
  not_adjusted <- setdiff(names(r), c("p_adjusted", "p_refit_adjusted"))
  expect_equal(simple[not_adjusted], r[1, not_adjusted], tolerance = 1e-3)
  # all but one group: the whole set, as without `free`
  two <- constraint_tests(ct_fit("three"), free = tibble::tibble(parameter = "textual =~ x5", group = list(2:3)))
  all <- constraint_tests(ct_fit("three"))
  expect_identical(two[c("groups", "df")], tibble::tibble(groups = "b, c", df = 2L))
  expect_equal(two$x2, all$x2[ct_par(all) == "textual=~x5"], tolerance = 1e-10)
})

test_that("a table: joint release of different parameters in different groups", {
  skip_on_cran()
  groups <- c("a", "b", "c")
  free <- tibble::tribble(
    ~release, ~parameter,                         ~group,
    "joint",  "visual =~ x3",                     "a",
    "joint",  c("textual =~ x5", "speed =~ x8"),  c("b", "c"),
    NA,       "visual =~ x2",                     "c"
  )
  fit <- ct_fit("three")
  r <- constraint_tests(fit, free = free, refit = TRUE)
  expect_setequal(r$release, c("joint", "visual=~x2.c"))
  r <- r[r$release == "joint", ]
  own <- ct_three(groups, "visual =~ x1 + x2 + c(q, p, p)*x3\ntextual =~ x4 + c(r, s, t)*x5 + x6
                           speed =~ x7 + c(u, v, w)*x8 + x9")
  expect_refit(r, fit, own)
  expect_identical(r$df, 5L)
  par <- c("visual=~x3", "textual=~x5", "speed=~x8")
  expect_named(r$est_refit[[1]], paste0(rep(par, each = 3), ".", groups))
  expect_equal(unname(r$est_refit[[1]]), ct_est(own, par), tolerance = 1e-4)
})

test_that("some parameters of a set within one group are released", {
  skip_on_cran()
  model <- "visual =~ x1 + %s*x2 + %s*x3\ntextual =~ x4 + %s*x5 + x6"
  fit <- .fit_hs_cont(sprintf(model, "a", "a", "a"))
  # the first member is the one that lavaan ties the others to
  r <- constraint_tests(fit, free = list("visual =~ x2", c("visual =~ x2", "textual =~ x5")), refit = TRUE)
  first <- r[r$release == "visual=~x2", ]
  expect_refit(first, fit, .fit_hs_cont(sprintf(model, "b", "a", "a")))
  expect_named(first$epv[[1]], c("visual=~x2", "visual=~x3", "textual=~x5"))
  expect_equal(first$epv[[1]][[2]], first$epv[[1]][[3]], tolerance = 1e-6)
  # two of three members are the whole set
  whole <- constraint_tests(fit)
  expect_equal(r$x2[r$release != "visual=~x2"], whole$x2, tolerance = 1e-10)
  expect_identical(r$df[r$release != "visual=~x2"], 2L)
  # `a` still belongs to x2 in b == 2*a, although x2 leaves the set
  rest <- "\ntextual =~ x4 + b*x5 + x6\nb == 2*a"
  fit <- .fit_hs_cont(paste0("visual =~ x1 + a*x2 + a*x3 + a*x7", rest))
  r <- suppressWarnings(constraint_tests(fit, free = "visual =~ x2", refit = TRUE))
  expect_refit(r, fit, .fit_hs_cont(paste0("visual =~ x1 + a*x2 + c*x3 + c*x7", rest)))
})

test_that("all groups: vector, list and table are the same, also one of two groups", {
  skip_on_cran()
  fit <- ct_fit("ml")
  v <- constraint_tests(fit, free = c("x3 ~ 1", "x7 ~ 1"))
  expect_identical(constraint_tests(fit, free = list(c("x3 ~ 1", "x7 ~ 1"))), v)
  expect_identical(constraint_tests(fit, free = tibble::tibble(parameter = list(c("x3 ~ 1", "x7 ~ 1")))), v)
  expect_identical(constraint_tests(fit, free = tibble::tibble(
    release = v$release, parameter = c("x3 ~ 1", "x7 ~ 1"), group = list(NULL, NA)
  )), v)
  one <- constraint_tests(fit, free = tibble::tibble(parameter = list(c("x3 ~ 1", "x7 ~ 1")), group = "Pasteur"))
  same <- setdiff(names(v), c("release", "groups"))
  expect_equal(one[same], v[same], tolerance = 1e-10)
  expect_identical(one[c("release", "groups")],
                   tibble::tibble(release = "x3~1.Pasteur + x7~1.Pasteur", groups = "Pasteur"))
})

test_that("refitted models with scaled tests, labels and constraints that stay", {
  skip_on_cran()
  mlr <- constraint_tests(ct_fit("mlr"), free = "x7 ~ 1", refit = TRUE)
  expect_refit(mlr, ct_fit("mlr"), .fit_hs_cont(
    group = "school", group.equal = c("loadings", "intercepts"), group.partial = "x7 ~ 1", estimator = "MLR"
  ), method = "satorra.2000")

  wlsmv <- constraint_tests(ct_fit("wlsmv"), free = c("speed =~ x9", "textual =~ x5"), refit = TRUE)
  partial <- lavaan::cfa(.model_hs_ord, .hs_ord(), ordered = TRUE, group = "school",
                         group.equal = c("thresholds", "loadings"),
                         group.partial = c("speed =~ x9", "textual =~ x5"))
  expect_refit(wlsmv, ct_fit("wlsmv"), partial)
  expect_equal(unname(wlsmv$est_refit[[1]]), ct_est(partial, c("speed=~x9", "textual=~x5")),
               tolerance = 1e-4)

  # `a` still belongs to x2 in b == 2*a after its release from x3
  model <- "visual =~ x1 + a*x2 + %s*x3\ntextual =~ x4 + b*x5 + b*x6\nab := a*b\nb == 2*a"
  fit <- .fit_hs_cont(sprintf(model, "a"))
  expect_warning(r <- constraint_tests(fit, free = "visual =~ x3", refit = TRUE), "stays in place")
  expect_refit(r, fit, .fit_hs_cont(sprintf(model, "c")))
  expect_named(r$est_refit[[1]], c("visual=~x2", "visual=~x3"))
})

test_that("three groups: one joint test that does not depend on the order of the groups", {
  skip_on_cran()
  r <- constraint_tests(ct_fit("three"))
  o <- constraint_tests(ct_three(c("c", "b", "a")))
  k <- match(ct_par(r), ct_par(o))
  expect_identical(r$df, rep(2L, 6))
  expect_equal(r$x2, o$x2[k], tolerance = 1e-4)
  expect_identical(r$groups[1], "a, b, c")
  for (i in seq_len(nrow(r))) {
    expect_equal(r$epv[[i]], o$epv[[k[i]]][c("a", "b", "c")], tolerance = 1e-3)
  }
  # close to the refitted model: likelihood ratio test and estimates
  i <- which(ct_par(r) == "textual=~x5")
  free <- ct_three(c("a", "b", "c"), group.partial = "textual =~ x5")
  lrt <- lavaan::lavTestLRT(ct_fit("three"), free)
  expect_identical(lrt[["Df diff"]][2], 2L)
  expect_equal(r$x2[i], lrt[["Chisq diff"]][2], tolerance = 0.1)
  pt <- lavaan::parTable(free)
  expect_equal(unname(r$epv[[i]]), pt$est[ct_par(pt) == "textual=~x5"], tolerance = 0.02)
})

test_that("equal labels within a group and in some groups only", {
  r <- constraint_tests(ct_fit("labels"))
  expect_identical(as.list(r[c("lhs", "op", "rhs")]), list(lhs = "visual", op = "=~", rhs = "x2, x3"))
  expect_false("groups" %in% names(r))
  expect_equal(r$x2, lavaan::lavTestScore(ct_fit("labels"))$test$X2, tolerance = 1e-8)
  expect_named(r$epv[[1]], c("visual=~x2", "visual=~x3"))

  skip_on_cran()
  # in one group; the same parameters in both groups; one parameter in two of three groups
  model <- "visual =~ x1 + c(%s)*x2 + c(%s)*x3\ntextual =~ x4 + x5 + x6"
  one <- constraint_tests(.fit_hs_cont(sprintf(model, "a, b", "a, d"), group = "school"))
  expect_identical(one$groups, "Pasteur")
  expect_named(one$epv[[1]], c("visual=~x2", "visual=~x3"))
  all <- constraint_tests(.fit_hs_cont(sprintf(model, "a, a", "a, a"), group = "school"))
  expect_identical(all$df, 3L)
  expect_named(all$epv[[1]], c("visual=~x2.Pasteur", "visual=~x3.Pasteur",
                               "visual=~x2.Grant-White", "visual=~x3.Grant-White"))
  d <- .hs_cont()
  d$g <- ifelse(d$school == "Pasteur", "a", ifelse(d$sex == 1, "b", "c"))
  some <- constraint_tests(lavaan::cfa("visual =~ x1 + c(a, b, a)*x2 + x3", data = d, group = "g"))
  expect_identical(some[c("groups", "df")], tibble::tibble(groups = "a, c", df = 1L))
  expect_named(some$epv[[1]], c("a", "c"))
})

test_that("other constraints stay in place, with one warning", {
  skip_on_cran()
  model <- "visual =~ x1 + a*x2 + b*x3\ntextual =~ x4 + c*x5 + d*x6"
  fit <- .fit_hs_cont(paste(model, "\na == 2*b\nc == d\na + c == 2"))
  w <- testthat::capture_warnings(r <- constraint_tests(fit))
  expect_length(w, 1)
  expect_match(w, "2 constraints.*a == 2\\*b.*lavTestScore")
  expect_identical(r$rhs, "x5, x6")
  expect_equal(r$x2, lavaan::lavTestScore(fit)$uni$X2[2], tolerance = 1e-8)
  expect_error(constraint_tests(.fit_hs_cont(paste(model, "\na == 2*b"))),
               "no equal parameters.*a == 2\\*b")
  # equalities that follow from other constraints
  fixed <- .fit_hs_cont(paste(model, "\na == b\na == 0.7\nb == 0.7"))
  w <- testthat::capture_warnings(r <- constraint_tests(fixed))
  expect_match(w[2], "visual=~x2, visual=~x3: other constraints")
  expect_identical(r$x2, NA_real_)
})

test_that("repeated constraints do not count as degrees of freedom", {
  skip_on_cran()
  # a == b, b == c and a == c is the same model as one label
  repeated <- "visual =~ x1 + a*x2 + b*x3\ntextual =~ x4 + c*x5 + x6\na == b\nb == c\na == c"
  once     <- "visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + a*x5 + x6"
  r <- constraint_tests(.fit_hs_cont(repeated, estimator = "MLR"))
  expect_identical(r$df, 2L)
  expect_equal(r, constraint_tests(.fit_hs_cont(once, estimator = "MLR")), tolerance = 1e-4)
  # lavaan holds the intercepts equal twice with effect coding; the model is equivalent
  coded <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"),
                        estimator = "MLR", effect.coding = TRUE)
  expect_warning(r <- constraint_tests(coded, op = "~1"), "visual=~x1.Pasteur == 3-")
  o <- constraint_tests(ct_fit("mlr"), op = "~1")
  expect_equal(r$x2, o$x2[match(r$lhs, o$lhs)], tolerance = 1e-3)
})

test_that("a set whose release is not identified has no test", {
  skip_on_cran()
  # the only equal intercept of `visual` defines its latent mean
  fit <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"),
                      group.partial = c("x1 ~ 1", "x2 ~ 1"))
  w <- testthat::capture_warnings(r <- constraint_tests(fit))
  expect_length(w, 1)
  expect_match(w, "No test for x3~1 \\(Pasteur, Grant-White\\): .*not identified")
  last <- nrow(r)
  expect_identical(r$lhs[last], "x3")
  expect_true(all(is.na(r[last, c("x2", "p_value", "p_adjusted")])))
  expect_identical(r$epv[[last]], c(Pasteur = NA_real_, "Grant-White" = NA_real_))
  expect_false(anyNA(r[-last, ]))
  expect_equal(r$p_adjusted[1], (last - 1) * r$p_value[1], tolerance = 1e-12)
  # equal thresholds of items with three categories: equivalent to the configural model
  thresholds <- .fit_hs_ord("visual =~ x1 + x2 + x3", group = "school", group.equal = "thresholds")
  expect_warning(r <- constraint_tests(thresholds), "and 1 more: .*not identified")
  expect_identical(r$x2, rep(NA_real_, 6))
})

test_that("sets can be identified alone and not together", {
  skip_on_cran()
  # all intercepts of a factor whose mean is free
  free <- list(all = c("x1 ~ 1", "x2 ~ 1", "x3 ~ 1"), "x3 ~ 1", two = c("x1 ~ 1", "x2 ~ 1"))
  w <- testthat::capture_warnings(r <- constraint_tests(ct_fit("ml"), free = free, refit = TRUE))
  expect_length(w, 1)
  expect_match(w, "test for all: .*not identified.*not refitted")
  expect_identical(r$release[3], "all")
  expect_true(all(is.na(r[3, c("x2", "p_value", "x2_refit", "p_refit", "p_refit_adjusted")])))
  expect_true(all(is.na(c(r$epv[[3]], r$est_refit[[3]]))))
  expect_false(anyNA(unlist(r[-3, -1])))
  expect_equal(r$p_refit_adjusted[1:2], stats::p.adjust(r$p_refit[1:2], "holm"), tolerance = 1e-12)
})

test_that("a refit that fails or is inadmissible gives a warning with the name of the release", {
  skip_on_cran()
  # few iterations are enough for the estimates as starting values, but not for the released model
  few <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"), start = ct_fit("ml"),
                      control = list(iter.max = 8))
  free <- list("x3 ~ 1", "x7 ~ 1")
  w <- testthat::capture_warnings(r <- constraint_tests(few, free = free, refit = TRUE))
  expect_length(w, 1)
  expect_match(w, "x3~1; x7~1: lavaan did not converge")
  expect_true(all(is.na(unlist(r[c("x2_refit", "p_refit", "p_refit_adjusted", "est_refit")]))))
  expect_equal(r$x2, constraint_tests(ct_fit("ml"), free = free)$x2, tolerance = 1e-4)

  # a negative variance: the numbers stay
  d <- .hs_cont()
  d <- d[withr::with_seed(7, sample(nrow(d), 90)), ]
  small <- lavaan::cfa(.model_hs_ord, d, group = "school", group.equal = c("loadings", "intercepts"))
  expect_warning(r <- constraint_tests(small, free = list("speed =~ x8", "x3 ~ 1"), refit = TRUE),
                 "equalities of speed=~x8: .*variances are negative")
  expect_false(anyNA(unlist(r[-1])))
})

test_that("statistics that lavaan gets wrong are not returned", {
  skip_on_cran()
  # variables on very different scales
  d <- .hs_cont()
  d$x2 <- d$x2 * 100
  d$x3 <- d$x3 / 100
  fit <- suppressMessages(suppressWarnings(
    lavaan::cfa(.model_hs_ord, data = d, group = "school", group.equal = c("loadings", "intercepts"))
  ))
  r <- suppressWarnings(constraint_tests(fit))
  o <- constraint_tests(ct_fit("ml"))
  tested <- !is.na(r$x2)
  expect_equal(r$x2[tested], o$x2[match(ct_par(r), ct_par(o))][tested], tolerance = 1e-3)
  if (!all(tested)) expect_warning(constraint_tests(fit), "similar scales")
  # the refitted models do not depend on it
  refitted <- suppressMessages(suppressWarnings(constraint_tests(fit, free = "x3 ~ 1", refit = TRUE)))
  o <- constraint_tests(ct_fit("ml"), free = "x3 ~ 1", refit = TRUE)
  expect_equal(refitted$x2_refit, o$x2_refit, tolerance = 1e-3)
  expect_equal(refitted$est_refit[[1]] * 100, o$est_refit[[1]], tolerance = 1e-3)
  # an estimate at its bound
  model <- "visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + b*x5 + x6\nb < "
  expect_error(constraint_tests(.fit_hs_cont(paste0(model, "0.9"))), "at a bound")
  expect_equal(constraint_tests(.fit_hs_cont(paste0(model, "5"))), constraint_tests(ct_fit("labels")),
               tolerance = 1e-4)
})

test_that("warnings come once", {
  skip_on_cran()
  uls <- .fit_hs_cont(group = "school", group.equal = "loadings", estimator = "ULS",
                      se = "standard", test = "standard")
  w <- testthat::capture_warnings(r <- constraint_tests(uls))
  expect_length(w, 1)
  expect_match(w, "chi-square.*`x2`, `p_value` and `p_adjusted` are NA.*WLSMV")
  for (v in c("x2", "p_value", "p_adjusted")) expect_identical(r[[v]], rep(NA_real_, 6))
  expect_false(anyNA(unlist(r$epv)))
  w <- testthat::capture_warnings(r <- constraint_tests(uls, refit = TRUE))
  expect_length(w, 1)
  expect_match(w, "`x2_refit`, `p_refit` and `p_refit_adjusted` are NA")
  expect_identical(r$x2_refit, rep(NA_real_, 6))
  expect_false(anyNA(unlist(r$est_refit)))
  # robust standard errors scale the score test only
  robust <- .fit_hs_cont(group = "school", group.equal = "loadings", estimator = "ULS",
                         se = "robust.sem", test = "standard")
  expect_warning(r <- constraint_tests(robust, free = "visual =~ x3", refit = TRUE), "no scaled test")
  expect_identical(is.na(c(r$x2, r$x2_refit)), c(FALSE, TRUE))
  # a warning of lavTestScore() for each set
  boot <- suppressWarnings(.fit_hs_cont(group = "school", group.equal = "loadings",
                                        se = "bootstrap", bootstrap = 5))
  w <- testthat::capture_warnings(constraint_tests(boot))
  expect_length(w, 1)
  expect_match(w, "bootstrap")
})

test_that("models without a test and invalid arguments are errors", {
  fit <- ct_fit("labels")
  expect_error(constraint_tests(1), "lavaan")
  expect_error(constraint_tests(fit, op = "="), "`op` must be")
  expect_error(constraint_tests(fit, p_adjust = "tukey"), "should be one of")
  expect_error(constraint_tests(.fit_cont()), "no equality constraints.*group.equal")
  expect_error(constraint_tests(fit, refit = NA), "`refit` must be TRUE or FALSE")
  expect_error(constraint_tests(fit, op = "=~", free = "visual =~ x2"), "either `op` or `free`")
  for (free in list(1, NA_character_, "", character(), list(), list("visual =~ x2", 2))) {
    expect_error(constraint_tests(fit, free = free), "`free` must be")
  }
  expect_error(constraint_tests(fit, free = c("visual =~ x2", "x9 ~ 1", "textual =~ x5")),
               "hold equal: x9~1; textual=~x5\\. .*released: visual=~x2; visual=~x3")
  table <- function(..., parameter = "visual =~ x2") tibble::tibble(parameter = parameter, ...)
  expect_error(constraint_tests(fit, free = table(groups = 1)), "Unknown columns: `groups`")
  expect_error(constraint_tests(fit, free = tibble::tibble(group = NA)), "column `parameter`")
  expect_error(constraint_tests(fit, free = table()[0, ]), "at least one row")
  expect_error(constraint_tests(fit, free = table(parameter = list(1))), "`free` must be")
  expect_error(constraint_tests(fit, free = table(group = list(c("a", NA)))), "`group` of `free` must")
  expect_error(constraint_tests(fit, free = table(group = 1)), "the model has only one")

  skip_on_cran()
  # groups that do not exist; numbers are labels if the labels are numbers
  expect_error(constraint_tests(ct_fit("three"), free = table(group = c("a", "z"))),
               "not in the model: z\\. Groups of the model: a; b; c")
  expect_error(constraint_tests(ct_fit("three"), free = table(group = 4)), "not in the model: 4")
  d <- .hs_cont()
  d$g <- c(20, 10, 30)[1 + d$sex * (d$school == "Pasteur")]
  numbers <- lavaan::cfa("visual =~ x1 + c(a, a, b)*x2 + x3", data = d, group = "g", group.label = c(20, 10, 30))
  r <- constraint_tests(numbers, free = table(group = 10))
  expect_identical(c(r$release, r$groups), c("visual=~x2.10", "10"))
  expect_error(constraint_tests(numbers, free = table(group = 2)), "not in the model: 2")
  expect_error(constraint_tests(numbers, free = table(group = 30)), "in the named group: visual=~x2.30")

  labels <- "visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + b*x5 + x6"
  expect_error(constraint_tests(.fit_hs_cont(paste(labels, "\nb > a"))), "inequality")
  sam <- lavaan::sam(paste(labels, "\ntextual ~ visual"), data = .hs_cont())
  expect_error(constraint_tests(sam), "sam\\(\\)")
  efa <- lavaan::cfa("efa(\"f\")*f1 + efa(\"f\")*f2 =~ x1 + x2 + x3 + x4 + x5 + x6",
                     data = .hs_cont(), group = "school", group.equal = "loadings")
  expect_error(constraint_tests(efa), "efa\\(\\)")
})
