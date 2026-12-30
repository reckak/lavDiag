# Helpers of compare_fit() ----------------------------------------------------------------

# Models and checks -----------------------------------------------------------------------

#' Names of the models: the names of the arguments, otherwise their expressions
#' @param given `names()` of the arguments, or `NULL`.
#' @param exprs List of the expressions of the arguments. With `do.call()` they are the models
#'   themselves, which have no short name.
#' @keywords internal
#' @noRd
.cf_names <- function(given, exprs) {
  if (is.null(given)) given <- rep("", length(exprs))
  auto <- vapply(seq_along(exprs), function(i) {
    if (is.language(exprs[[i]])) deparse1(exprs[[i]]) else paste("model", i)
  }, character(1))
  names <- ifelse(is.na(given) | given == "", auto, given)
  twice <- unique(names[duplicated(names)])
  if (length(twice) > 0L) {
    rlang::abort(paste0(
      "The models must have different names. Used more than once: ", .cf_quote(twice), "."
    ))
  }
  names
}

.cf_quote <- function(x) paste0("`", x, "`", collapse = ", ")

.cf_check_models <- function(fits) {
  if (length(fits) < 2L) {
    rlang::abort("compare_fit() needs two or more fitted lavaan models, e.g. compare_fit(fit1, fit2).")
  }
  for (name in names(fits)) {
    fit <- fits[[name]]
    tryCatch(.assert_lavaan_fit(fit), error = function(e) {
      rlang::abort(paste0("Model `", name, "`: ", conditionMessage(e)))
    })
    if (inherits(fit, "blavaan")) {
      rlang::abort(paste0("Model `", name, "`: compare_fit() does not support blavaan models."))
    }
    # lavaan computes the fit measures and residuals of these models for the structural part only
    if (!is.null(fit@internal$sam.method)) {
      rlang::abort(paste0(
        "Model `", name, "`: compare_fit() does not support models fitted with lavaan::sam()."
      ))
    }
  }
}

#' Stop if the models were not fitted to the same data in the same way
#'
#' The first difference that is found is reported. The order goes from causes to consequences: other
#' variables, for example, often lead to other numbers of cases.
#' @param fits Named list of lavaan fits.
#' @keywords internal
#' @noRd
.cf_check_comparable <- function(fits) {
  opts <- lapply(fits, lavaan::lavInspect, "options")
  same <- function(values, what, hint) {
    if (length(unique(values)) == 1L) return(invisible(NULL))
    rlang::abort(paste0(
      "The models cannot be compared, because they differ in ", what, " (",
      paste0("`", names(fits), "`: ", values, collapse = "; "), "). ", hint
    ))
  }
  # For sets of variables, show those that not all models have
  same_set <- function(sets, what, hint) {
    common <- Reduce(intersect, sets)
    same(vapply(sets, function(x) {
      x <- sort(setdiff(x, common))
      if (length(x) == 0L) return(if (length(common) > 0L) "no others" else "none")
      paste(x, collapse = ", ")
    }, character(1)), what, hint)
  }
  same_data <- "Fit all models to the same data."

  same_set(lapply(fits, lavaan::lavNames, "ov"), "the observed variables",
           "To leave a variable out of a model, keep it there and fix its loadings or regressions to zero.")
  same_set(lapply(fits, lavaan::lavNames, "ov.ord"), "the variables treated as ordered",
           "Use the same argument `ordered` for all models.")
  same(vapply(fits, function(fit) {
    if (lavaan::lavInspect(fit, "ngroups") == 1L) return("one group")
    paste(lavaan::lavInspect(fit, "group.label"), collapse = ", ")
  }, character(1)), "the groups or their order", "Use the same groups in all models.")
  same(vapply(fits, function(fit) {
    paste(lavaan::lavInspect(fit, "nobs"), collapse = " + ")
  }, character(1)), "the number of cases", same_data)

  same(vapply(opts, function(o) {
    paste0(o$estimator, if (identical(o$likelihood, "wishart")) " with likelihood = \"wishart\"")
  }, character(1)), "the estimator", "Refit the models with the same estimator and test.")
  tests <- vapply(fits, .cf_test_name, character(1))
  same(tests, "the test statistic", "Refit the models with the same estimator and test.")
  if (tests[1L] == "none") {
    rlang::abort(paste0(
      "The models were fitted with test = \"none\", and lavaan then has no fit measures. Refit them ",
      "with a test statistic."
    ))
  }
  same(vapply(opts, function(o) o$missing, character(1)), "the treatment of missing values",
       "Use the same argument `missing` for all models.")
  same(vapply(fits, function(fit) {
    paste(c(lavaan::lavInspect(fit, "cluster"), "none")[1L])
  }, character(1)), "the cluster variable", "Use the same argument `cluster` for all models.")
  same(vapply(fits, function(fit) {
    if (lavaan::lavInspect(fit, "meanstructure")) "yes" else "no"
  }, character(1)), "having a mean structure", "Refit all models with meanstructure = TRUE.")

  # The likelihood is conditional on the fixed covariates, so it depends on which ones they are
  same_set(lapply(fits, function(fit) {
    pt <- lavaan::parTable(fit)
    unique(pt$lhs[pt$exo > 0L & pt$op == "~~"])
  }), "the exogenous covariates treated as fixed", "Refit all models with fixed.x = FALSE.")
  same(vapply(opts, function(o) isTRUE(o$conditional.x), logical(1)), "`conditional.x`",
       "Use the same argument `conditional.x` for all models.")

  stats <- lapply(fits, .cf_sampstat)
  other <- !vapply(stats, .cf_same_sampstat, logical(1), stats[[1L]])
  if (any(other)) {
    rlang::abort(paste0(
      "The models cannot be compared, because they were fitted to different data: the sample ",
      "statistics of ", .cf_quote(names(fits)[other]), " differ from those of `", names(fits)[1L],
      "`. ", same_data
    ))
  }
}

#' Name of the test statistic that lavaan reports: the first scaled one, or `"standard"`
#'
#' The other tests of lavaan, such as `browne.residual.nt.model`, depend on the model and are not
#' used here. Only scaled tests have a scaling factor.
#' @return `"standard"`, `"none"` or the name of a scaled test.
#' @keywords internal
#' @noRd
.cf_test_name <- function(fit) {
  tests  <- lavaan::lavInspect(fit, "test")
  scaled <- vapply(tests, function(x) !is.null(x$scaling.factor), logical(1))
  tests[[if (any(scaled)) which(scaled)[1L] else 1L]]$test
}

#' Sample statistics of each group, as a list with one element per group
#' @keywords internal
#' @noRd
.cf_sampstat <- function(fit) {
  x <- lavaan::lavInspect(fit, "sampstat")
  if (lavaan::lavInspect(fit, "ngroups") == 1L) list(x) else unname(x)
}

#' Are the sample statistics of two models the same?
#'
#' Statistics are matched by name, because the order of the variables depends on the model syntax.
#' Differences are judged on the scale of the standard deviations. In fits to the same data with another
#' order of the variables they were below 1e-13, also with FIML and polychoric correlations.
#' @param x,y Results of `.cf_sampstat()` for models with the same variables and groups.
#' @keywords internal
#' @noRd
.cf_same_sampstat <- function(x, y, tol = 1e-6) {
  close <- function(a, b) length(a) == length(b) && !anyNA(b) && all(abs(a - b) < tol)
  # With conditional.x lavaan has separate statistics for the covariates
  parts <- list(c("cov", "mean"), c("res.cov", "res.int"), c("cov.x", "mean.x"))
  same_group <- function(a, b) {
    for (part in parts) {
      s <- a[[part[1L]]]
      if (is.null(s)) next
      v  <- rownames(s)
      if (!setequal(v, rownames(b[[part[1L]]]))) return(FALSE)
      sd <- sqrt(diag(s))
      if (!close(s / outer(sd, sd), b[[part[1L]]][v, v, drop = FALSE] / outer(sd, sd))) return(FALSE)
      m <- a[[part[2L]]]
      if (!is.null(m) && !close(m / sd, b[[part[2L]]][v] / sd)) return(FALSE)
    }
    for (th in intersect(c("th", "res.th"), names(a))) {
      if (!close(a[[th]], b[[th]][names(a[[th]])])) return(FALSE)
    }
    TRUE
  }
  all(mapply(same_group, x, y))
}

# Calls of lavaan -------------------------------------------------------------------------

#' Evaluate an expression and collect its error and warnings
#' @return A list: `value` (`NULL` after an error), `error` (message or `NULL`) and `warnings`. The
#'   messages of lavaan have line breaks, which are removed.
#' @keywords internal
#' @noRd
.cf_try <- function(expr) {
  text <- function(cond) trimws(gsub("\\s+", " ", conditionMessage(cond)))
  warnings <- character()
  error <- NULL
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      error <<- text(e)
      NULL
    }),
    warning = function(w) {
      warnings <<- c(warnings, text(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, error = error, warnings = unique(warnings))
}

#' Pass on messages as warnings, each different one once with the names of its models
#' @param model,text Vectors of the same length.
#' @keywords internal
#' @noRd
.cf_warn <- function(model, text) {
  for (msg in unique(text)) {
    rlang::warn(paste0(.cf_quote(unique(model[text == msg])), ": ", msg))
  }
}

# Global fit ------------------------------------------------------------------------------

#' Global fit indices, one variant for all models
#' @return Data frame with the columns `model` to `bic`.
#' @keywords internal
#' @noRd
.cf_global <- function(fits) {
  index <- c("cfi", "tli", "rmsea")
  wanted <- c("npar", "chisq", "df", "pvalue", "chisq.scaled", "df.scaled", "pvalue.scaled",
              index, paste0(index, ".scaled"), paste0(index, ".robust"), "srmr", "aic", "bic")
  results <- lapply(fits, function(fit) .cf_try(lavaan::fitMeasures(fit, wanted)))
  failed <- Filter(function(r) !is.null(r$error), results)
  if (length(failed) > 0L) {
    rlang::abort(paste0("lavaan cannot compute the fit measures of model `", names(failed)[1L], "`: ",
                        failed[[1L]]$error))
  }
  # One row per model; measures that lavaan does not have for a model are NA
  m <- do.call(rbind, lapply(results, function(r) as.numeric(unclass(r$value)[wanted])))
  colnames(m) <- wanted

  # lavaan warns that a model has no robust indices. They are not used then, and `variant` says so.
  text <- lapply(results, function(r) r$warnings[!grepl("lav_fit_catml_warn", r$warnings, fixed = TRUE)])
  .cf_warn(rep(names(fits), lengths(text)), unlist(text))

  scaled  <- .cf_test_name(fits[[1L]]) != "standard"
  variant <- if (all(is.finite(m[, paste0(index, ".robust")]))) "robust" else
    if (scaled) "scaled" else "standard"
  pick <- function(name, suffix) unname(m[, paste0(name, suffix)])
  test  <- if (scaled) ".scaled" else ""
  index <- if (variant == "standard") "" else paste0(".", variant)
  data.frame(
    model = names(fits), npar = as.integer(m[, "npar"]),
    chisq = pick("chisq", test), df = pick("df", test), p_value = pick("pvalue", test),
    variant = variant,
    cfi = pick("cfi", index), tli = pick("tli", index), rmsea = pick("rmsea", index),
    srmr = pick("srmr", ""), aic = pick("aic", ""), bic = pick("bic", "")
  )
}

# Local fit -------------------------------------------------------------------------------

#' Largest residual correlation and number of significant ones
#' @return Data frame with the columns `max_abs_resid` and `n_resid_sig`.
#' @keywords internal
#' @noRd
.cf_local <- function(fits) {
  model <- text <- character()
  add <- function(name, msg) {
    model <<- c(model, rep(name, length(msg)))
    text  <<- c(text, msg)
  }
  max_abs <- rep(NA_real_, length(fits))
  n_sig   <- rep(NA_integer_, length(fits))
  for (i in seq_along(fits)) {
    name <- names(fits)[i]
    r <- .cf_try(resid_cor(fits[[i]]))
    add(name, r$warnings)
    reason <- r$error
    if (!is.null(reason)) {
      # The residuals alone need no covariance matrix
      r <- .cf_try(.resid_cor_table(fits[[i]], "cor.bentler", se = FALSE))
      add(name, r$warnings)
    } else if (is.null(r$value$p_adjusted) || anyNA(r$value$p_adjusted)) {
      reason <- "some residual correlations have no p-value."
    } else {
      n_sig[i] <- sum(r$value$p_adjusted < 0.05)
    }
    if (NROW(r$value) > 0L) max_abs[i] <- max(r$value$abs_cor)
    if (!is.null(reason)) {
      add(name, paste0(if (is.null(r$error)) "`n_resid_sig` is NA: " else
        "`max_abs_resid` and `n_resid_sig` are NA: ", reason))
    }
  }
  .cf_warn(model, text)
  data.frame(max_abs_resid = max_abs, n_resid_sig = n_sig)
}

# Comparison with the reference -----------------------------------------------------------

#' Nesting and chi-square difference test of each model and its reference
#' @param fits Named list of fits.
#' @param ref Number of the reference of each model; the first model has none.
#' @return Data frame with the columns `nested`, `chisq_diff`, `df_diff` and `p_value_diff`.
#' @keywords internal
#' @noRd
.cf_tests <- function(fits, ref) {
  n <- length(fits)
  out <- data.frame(nested = rep(NA, n), chisq_diff = NA_real_, df_diff = NA_real_,
                    p_value_diff = NA_real_)
  # Degrees of freedom of the model; those of a scaled test can be adjusted
  df     <- vapply(fits, function(fit) lavaan::lavInspect(fit, "test")[[1L]]$df, numeric(1))
  scaled <- .cf_test_name(fits[[1L]]) != "standard"
  estimator <- lavaan::lavInspect(fits[[1L]], "options")$estimator
  # Same distinction as in modification_indices(): the statistic is no chi-square variable
  not_chisq <- !scaled && estimator %in% c("ULS", "DWLS")
  untested  <- FALSE

  for (i in seq_len(n)[-1L]) {
    pair  <- fits[c(ref[i], i)]
    label <- paste0("`", names(pair)[1L], "` and `", names(pair)[2L], "`: ")
    net <- .cf_nested(pair, df[c(ref[i], i)])
    out$nested[i] <- net$nested
    if (is.na(net$nested)) {
      rlang::warn(paste0(label, "lavaan::lavTestNET() cannot decide whether the models are nested, so ",
                         "there is no chi-square difference test. ", net$reason))
    }
    if (!isTRUE(net$nested) || df[i] == df[ref[i]]) next
    if (not_chisq) {
      untested <- TRUE
      next
    }
    test <- .cf_lrt(pair, scaled)
    if (is.null(test$value)) {
      rlang::warn(paste0(label, "there is no chi-square difference test, because lavaan could not ",
                         "compute it. ", test$text[1L]))
      next
    }
    for (msg in test$text) rlang::warn(paste0(label, msg))
    out[i, c("chisq_diff", "df_diff", "p_value_diff")] <- test$value
  }
  if (untested) {
    rlang::warn(paste0(
      "There is no chi-square difference test for these ", estimator, " fits, because their test ",
      "statistic does not have a chi-square distribution. Refit the models with a scaled test, for ",
      "example with estimator = \"WLSMV\" or \"ULSMV\"."
    ))
  }
  out
}

#' Is one of two models nested in the other?
#'
#' The element `[i, j]` of the matrix of `lavaan::lavTestNET()` says whether model i is nested in
#' model j. lavaan fills it for the model with more degrees of freedom in the other one, and in both
#' directions if they have the same number; the models are then equivalent or not nested.
#' @param pair List of two fits.
#' @param df Their degrees of freedom.
#' @return A list: `nested` and, if it is `NA`, the `reason`.
#' @keywords internal
#' @noRd
.cf_nested <- function(pair, df) {
  net <- .cf_try(lavaan::lavTestNET(pair[[1L]], pair[[2L]], model_names = c("a", "b")))
  if (!is.null(net$error)) return(list(nested = NA, reason = net$error))
  # The names of the rows contain the degrees of freedom, those of the columns do not
  matrix_of <- function(x) {
    rownames(x) <- colnames(x)
    x
  }
  nested <- matrix_of(net$value$nested)
  reason <- matrix_of(net$value$reason)
  cells  <- rbind(if (df[1L] >= df[2L]) c("a", "b"), if (df[2L] >= df[1L]) c("b", "a"))
  reason <- setdiff(gsub("\\s+", " ", reason[cells]), "")
  list(
    nested = all(nested[cells]),
    reason = if (length(reason) > 0L) paste0("Reason: ", reason[1L], ".") else
      "The result of the check was inconclusive."
  )
}

#' Chi-square difference test of two nested models
#'
#' For the tests of MLR and MLM, `lavTestLRT()` uses the method `"satorra.bentler.2001"` by default. It
#' computes the scaling factor from those of the two models, which is unstable (`dev/decisions.md`,
#' entry 67). `"satorra.2000"` computes it for the difference itself, as lavaan does by default for WLSMV;
#' the statistic is scaled and shifted, which is the same as scaled for one degree of freedom. All
#' other fits keep lavaan's default.
#'
#' If the scaled test fails, lavaan returns the unscaled test with a warning. That is another test than
#' the one of the other rows, and with `"WLSMV"` it has no chi-square distribution, so it counts as not
#' computed. There is no second attempt with another method.
#' @param pair Named list of two nested fits.
#' @param scaled Do the models have a scaled test?
#' @return A list: `value` (statistic, degrees of freedom and p-value, or `NULL`) and `text` (the
#'   messages of lavaan, the cause of a failure first).
#' @keywords internal
#' @noRd
.cf_lrt <- function(pair, scaled) {
  # the rule by which lavaan 0.7-4 chooses "satorra.bentler.2001"
  sb2001 <- lavaan::lavInspect(pair[[1L]], "options")$estimator != "PML" &&
    .cf_test_name(pair[[1L]]) %in% c("satorra.bentler", "yuan.bentler", "yuan.bentler.mplus")
  lrt <- .cf_try(lavaan::lavTestLRT(pair[[1L]], pair[[2L]], check_nested = FALSE,
                                    method = if (sb2001) "satorra.2000" else "default",
                                    model_names = names(pair)))
  ok <- is.null(lrt$error) && identical(attr(lrt$value, "scaled"), scaled)
  value <- if (ok) as.numeric(unlist(lrt$value[2L, c("Chisq diff", "Df diff", "Pr(>Chisq)")]))
  list(
    value = if (ok && !anyNA(value)) value,
    text  = if (is.null(lrt$error)) lrt$warnings else lrt$error
  )
}
