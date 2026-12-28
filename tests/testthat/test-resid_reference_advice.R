# Errors about a reference that is not available for the model, in resid_qq(),
# hopper_plot() and resid_reference(): the message names a call that works or, if there is
# none, says why the model has no reference (dev/decisions.md, entries 32 and 34).
# The checks themselves are tested in test-resid_reference_helpers.R and
# test-resid_qq_helpers.R.

# The calls that are tested: a function with its defaults, and resid_reference(plot = "qq"),
# whose recommended calls must keep this argument
adv_qq_table  <- "resid_reference_qq"
adv_functions <- c("resid_qq", "hopper_plot", "resid_reference", adv_qq_table)
adv_sat  <- "f =~ x1 + x2 + x3"
adv_pair <- "f =~ 1*x1 + 1*x2\n x1 ~~ v*x1\n x2 ~~ v*x2"

# Model fitted to the covariance matrix of the data of .fit_hs_cont()
adv_cov <- function(model = .model_hs_ord, ...) {
  s <- stats::cov(.hs_cont()[paste0("x", 1:9)])
  lavaan::cfa(model, sample.cov = s, sample.nobs = 301, ...)
}

adv_text <- function(fun, reference, information) {
  qq <- fun == adv_qq_table
  paste0(if (qq) "resid_reference" else fun, "(fit, reference = \"", reference,
         "\", information = \"", information, "\"", if (qq) ", plot = \"qq\"", ")")
}

# Error message ("" if there is none) and number of warnings of a call given as text
adv_run <- function(text, fit, n_draws = 20) {
  cl <- str2lang(text)
  cl$n_draws <- n_draws
  cl$seed    <- 1
  n_warnings <- 0
  msg <- withCallingHandlers(
    tryCatch({
      eval(cl, list(fit = fit))
      ""
    }, error = conditionMessage),
    warning = function(w) {
      n_warnings <<- n_warnings + 1
      invokeRestart("muffleWarning")
    }
  )
  list(msg = msg, n_warnings = n_warnings)
}

adv_error <- function(fit, fun, reference, information = "expected") {
  adv_run(adv_text(fun, reference, information), fit)$msg
}

# What the messages of all calls for one fit do wrong; character() if nothing. `functions`:
# elements of `adv_functions`.
adv_violations <- function(fit, functions = adv_functions) {
  combos <- expand.grid(reference = c("robust", "normal"), information = c("expected", "observed"),
                        stringsAsFactors = FALSE)
  a_call <- "(resid_qq|hopper_plot|resid_reference)\\([^`]*\\)"
  form   <- paste0(" Use `(resid_qq|hopper_plot|resid_reference)\\(fit, reference = ",
                   "\"(robust|normal)\", information = \"(expected|observed)\"",
                   "(, plot = \"qq\")?\\)`\\.$")
  # the fixed advice of earlier versions
  old    <- "use reference|Use `reference|Only reference|use `information|leave `information`"
  bad    <- character()
  for (fun in functions) {
    texts <- adv_text(fun, combos$reference, combos$information)
    runs  <- lapply(texts, adv_run, fit = fit)
    names(runs) <- texts
    fails <- vapply(runs, function(r) nzchar(r$msg), NA)
    for (text in texts[fails]) {
      msg   <- runs[[text]]$msg
      note  <- function(...) bad <<- c(bad, paste0(text, ": ", ..., "\n  ", msg))
      calls <- regmatches(msg, gregexpr(a_call, msg))[[1]]
      if (grepl(old, msg)) note("old advice")
      if (runs[[text]]$n_warnings) note("a warning in addition to the error")
      if (length(calls) == 0L) {
        if (grepl("Use `", msg)) note("advice in another form")
        if (!all(fails)) note("no advice, although ", texts[!fails][1], " works")
      } else {
        if (length(calls) > 1L || !grepl(form, msg)) note("not exactly one call in the agreed form")
        if (calls[1] == text) note("recommends the same call")
        # one of the calls above, letter for letter
        if (!calls[1] %in% texts) note("recommends another function, table or call")
        again <- if (calls[1] %in% texts) runs[[calls[1]]] else adv_run(calls[1], fit)
        if (nzchar(again$msg)) note("the recommended call fails")
      }
    }
  }
  bad
}

# ---- The rule, for many models -------------------------------------------------

test_that("an error about the reference recommends a call that works, or none exists", {
  # a model with two references, one with one of them, and one without any
  expect_identical(adv_violations(.fit_hs_cont(estimator = "MLR"), "resid_qq"), character())
  expect_identical(adv_violations(adv_cov(), "hopper_plot"), character())
  expect_identical(adv_violations(.fit_cont(), "resid_reference"), character())
  expect_identical(adv_violations(adv_cov(), adv_qq_table), character())

  skip_on_cran()
  # One fit for each main reason why a reference is not available, or why only one of them is.
  # The four functions share two engines, so that two functions are enough here.
  q <- function(expr) suppressMessages(suppressWarnings(expr))
  d <- .hs_cont()
  withr::with_seed(1, {
    d$cl   <- sample(rep(1:43, 7))
    boot   <- q(.fit_hs_cont(se = "bootstrap", bootstrap = 5))
  })
  fits <- list(
    ml              = .fit_hs_cont(),
    fiml            = .fit_hs_cont(missing = "ml", n_miss = 30),
    fiml_mlr_exp    = .fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30,
                                   information = "expected"),
    cov_observed    = adv_cov(information = "observed"),
    cov_uls         = adv_cov(estimator = "ULS", se = "none"),
    bootstrap       = boot,
    # uncorrelated factors of three indicators: see `.resid_acov_check()`
    orth_fiml       = .fit_hs_cont(missing = "ml", n_miss = 30, orthogonal = TRUE),
    bounds          = .fit_hs_cont(estimator = "MLR", bounds = "standard"),
    ord             = .fit_hs_ord(),
    clustered       = lavaan::cfa(.model_hs_ord, d, cluster = "cl"),
    # the information matrix is singular
    not_identified  = q(lavaan::cfa("f =~ x1 + x2", d)),
    # one residual correlation, without variance under the expected information; the Q-Q
    # plot has nothing to compare with the observed one either
    one_pair        = lavaan::cfa(adv_pair, d)
  )
  for (nm in names(fits)) {
    expect_identical(adv_violations(fits[[nm]], c("resid_qq", "hopper_plot")), character(),
                     info = nm)
  }
})

test_that("advice if only the comparison with lavaan fails: none, or the documented price", {
  skip_on_cran()
  # The units of the variables differ so much that the standard errors do not agree with
  # those of lavaan, for any reference
  d     <- .hs_cont()
  d$big <- 1e5 * d$x1
  units <- function(...) {
    suppressMessages(suppressWarnings(lavaan::cfa("f =~ big + x2 + x3 + x4", d, ...)))
  }
  fit    <- units()
  differ <- "the standard errors differ from those of lavaan"
  for (fun in c("resid_qq", "hopper_plot")) {
    # the other references are tried with the comparison as well; the reason is given once
    for (args in list(c("robust", "expected"), c("robust", "observed"), c("normal", "expected"))) {
      msg <- adv_error(fit, fun, args[1], args[2])
      expect_match(msg, "^No reference .* is available for .*this model\\. The reference ")
      expect_length(gregexpr(differ, msg)[[1]], 1)
      expect_match(msg, differ)
      expect_no_match(msg, "Use `")
    }
    # The accepted price of trying them without the comparison (dev/decisions.md, entry 34):
    # this request fails earlier, and the recommended call then fails in the comparison
    advised <- adv_text(fun, "normal", "expected")
    expect_match(adv_error(fit, fun, "normal", "observed"), paste0("Use `", advised, "`."),
                 fixed = TRUE)
    expect_match(adv_run(advised, fit)$msg, differ)
  }
  # the same for a request that fails because of the rule of the Q-Q plot
  fit <- units(estimator = "MLR")
  advised <- adv_text("resid_qq", "robust", "expected")
  expect_match(adv_error(fit, "resid_qq", "normal"), paste0("Use `", advised, "`."), fixed = TRUE)
  expect_match(adv_run(advised, fit)$msg, differ)
})

# ---- Texts -----------------------------------------------------------------------

test_that("the message gives the reason and the call that works", {
  skip_on_cran()
  # `information = "observed"` with normal theory. Before: always the robust reference
  for (fun in adv_functions) {
    expect_identical(
      adv_error(.fit_hs_cont(), fun, "normal", "observed"),
      paste0("`information = \"observed\"` is not available with `reference = \"normal\"`, which ",
             "always uses the expected information matrix. Use `",
             adv_text(fun, "normal", "expected"), "`.")
    )
  }
  # raw data needed. Before: "Only reference = "normal" is available."
  expect_identical(
    adv_error(adv_cov(), "resid_reference", "robust"),
    paste0("No reference for the residual correlations is available for reference = \"robust\": ",
           "it needs the raw data, and the model was fitted to summary statistics. Use ",
           "`resid_reference(fit, reference = \"normal\", information = \"expected\")`.")
  )
  # the rule of the Q-Q plot for "normal"; the call returns the same table
  expect_identical(
    adv_error(.fit_hs_cont(estimator = "MLR"), adv_qq_table, "normal"),
    paste0("`reference = \"normal\"` is not available for the Q-Q plot of a model with robust ",
           "standard errors (se = \"robust.huber.white\"): its z-statistics do not assume normal ",
           "data, but this reference does. Use `resid_reference(fit, reference = \"robust\", ",
           "information = \"expected\", plot = \"qq\")`.")
  )

  # models without normal theory. Before: "...; use reference = "robust"."
  d    <- .hs_cont()
  d$cl <- withr::with_seed(1, sample(rep(1:43, 7)))
  fits <- list(
    "models with categorical indicators" = .fit_hs_ord(),
    "the estimator \"ULS\""              = .fit_hs_cont(estimator = "ULSMV"),
    "clustered data"                     = lavaan::cfa(.model_hs_ord, d, cluster = "cl")
  )
  for (what in names(fits)) {
    expect_identical(
      adv_error(fits[[what]], "hopper_plot", "normal"),
      paste0("No reference for the residual correlations is available under normal theory ",
             "(reference = \"normal\") for ", what, ". Use ",
             "`hopper_plot(fit, reference = \"robust\", information = \"expected\")`.")
    )
  }

  # Only the observed information works. Before: "With missing values, use ..." in the
  # internal check, and "Use `reference = "robust"`." in the Q-Q plot, which failed
  fit <- .fit_hs_cont(missing = "ml", n_miss = 30, orthogonal = TRUE)
  for (fun in adv_functions) {
    msg <- adv_error(fit, fun, "robust")
    expect_match(msg, paste0("^The reference for the residual correlations failed an internal ",
                             "check: the residual correlation of x1-x2 is "))
    expect_match(msg, paste0("approximation does not hold for this model. Use `",
                             adv_text(fun, "robust", "observed"), "`."), fixed = TRUE)
  }
  for (fun in c("resid_qq", adv_qq_table)) {
    msg <- adv_error(fit, fun, "normal")
    expect_match(msg, "is not available for the Q-Q plot of a model fitted to data with missing")
    expect_match(msg, paste0("Use `", adv_text(fun, "robust", "observed"), "`."), fixed = TRUE)
  }
})

test_that("without any reference, the message gives the reason once or per reference", {
  # one reason for all, also if `information` was the first thing wrong
  zero_df <- paste0("No reference for the residual correlations is available for models with zero ",
                    "degrees of freedom: they reproduce the sample correlations exactly.")
  for (information in c("expected", "observed")) {
    expect_identical(adv_error(adv_cov(adv_sat), "hopper_plot", "normal", information), zero_df)
  }

  skip_on_cran()
  expect_identical(adv_error(.fit_ord(), "resid_qq", "normal"), zero_df)
  expect_identical(
    adv_error(.fit_hs_cont(estimator = "MLF"), "resid_qq", "normal", "observed"),
    paste0("No reference for the residual correlations is available for the first.order ",
           "information matrix (e.g. estimator = \"MLF\").")
  )

  # different reasons
  fit <- adv_cov(estimator = "ULS", se = "none")
  why <- paste0("`reference = \"robust\"` needs the raw data, and the model was fitted to summary ",
                "statistics. `reference = \"normal\"` is not available for the estimator \"ULS\".")
  for (ref in c("robust", "normal")) {
    expect_identical(
      adv_error(fit, "resid_reference", ref),
      paste0("No reference for the residual correlations is available for this model: ", why)
    )
    for (fun in c("resid_qq", adv_qq_table)) {
      expect_identical(
        adv_error(fit, fun, ref),
        paste0("No reference band is available for the Q-Q plot of this model: ", why)
      )
    }
  }
  # The Q-Q plot of one point: the other type of information passes the checks of the
  # reference, but the envelope has nothing to compare
  fit <- lavaan::cfa(adv_pair, .hs_cont())
  msg <- adv_error(fit, "resid_qq", "robust")
  expect_identical(adv_error(fit, adv_qq_table, "robust"), msg)
  expect_match(msg, paste0("^No reference band is available for the Q-Q plot of this model: with ",
                           "`reference = \"robust\", information = \"expected\"` and with ",
                           "`reference = \"normal\"`: No reference .* is zero\\. With ",
                           "`reference = \"robust\", information = \"observed\"`: No envelope"))
  expect_match(adv_error(fit, "hopper_plot", "robust"),
               "Use `hopper_plot(fit, reference = \"robust\", information = \"observed\")`.",
               fixed = TRUE)
})

test_that("a problem of the object itself is reported without advice", {
  fit <- suppressWarnings(.fit_hs_cont(control = list(iter.max = 2)))
  for (engine in list(.resid_qq_reference, .hopper_reference)) {
    expect_error(engine(lm(x1 ~ x2, .hs_cont())), "^`fit` must be a fitted lavaan")
    expect_error(engine(fit), "^lavaan convergence check failed")
  }
})

# ---- Parts -------------------------------------------------------------------------

test_that(".resid_ref_combinations() has the order in which alternatives are tried", {
  order_of <- function(...) do.call(paste, unname(.resid_ref_combinations(...)))
  expect_identical(order_of("robust", "expected"),
                   c("robust expected", "robust observed", "normal expected"))
  expect_identical(order_of("robust", "observed"),
                   c("robust observed", "robust expected", "normal expected"))
  expect_identical(order_of("normal", "expected"),
                   c("normal expected", "robust expected", "robust observed"))
  # the request does not exist
  expect_identical(order_of("normal", "observed"),
                   c("normal expected", "robust observed", "robust expected"))
})

test_that(".resid_ref_no_reference() combines the reasons", {
  combos <- .resid_ref_combinations("normal", "expected")
  text   <- function(normal, expected, observed, fun = "hopper_plot") {
    .resid_ref_no_reference(list(normal, expected, observed), combos, fun)
  }
  e    <- simpleError
  none <- "No reference for the residual correlations is available for this model"
  # numbers may differ; the message is that of the request
  expect_identical(
    text(e("No reference (1.5e-17)."), e("No reference (2)."), e("No reference (3).")),
    "No reference (1.5e-17)."
  )
  # it says that there is no reference, and ends with a full stop
  expect_identical(text(e("lavaan failed"), e("lavaan failed"), e("lavaan failed")),
                   paste0(none, ". lavaan failed."))
  expect_identical(text(e("A"), e("B"), e("B")),
                   paste0(none, ": with `reference = \"robust\"`: B. ",
                          "With `reference = \"normal\"`: A."))
  expect_identical(
    text(e("A"), e("A"), e("B")),
    paste0(none, ": with `reference = \"robust\", information = \"expected\"` and with ",
           "`reference = \"normal\"`: A. With `reference = \"robust\", information = ",
           "\"observed\"`: B.")
  )
  clause <- rlang::catch_cnd(rlang::abort("A", clause = "Normal: A."))
  expect_identical(
    text(clause, e("B"), e("C"), "resid_qq"),
    paste0("No reference band is available for the Q-Q plot of this model: with `reference = ",
           "\"robust\", information = \"expected\"`: B. With `reference = \"robust\", ",
           "information = \"observed\"`: C. Normal: A.")
  )
})

test_that("a call that works does not search for another reference", {
  # The search prepares the other references, which can take longer than the call itself
  local_mocked_bindings(.resid_ref_unavailable = function(...) stop("search"))
  for (engine in list(.resid_qq_reference, .hopper_reference)) {
    expect_s3_class(engine(.fit_hs_cont(estimator = "MLR"), n_draws = 20), "tbl_df")
    expect_error(engine(.fit_cont(), n_draws = 20), "search")
  }
})
