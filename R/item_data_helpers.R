#' @noRd
#' @keywords internal
# -- Utility: safe builder + small helpers for mgcv::gam ---------------------

.fit_gam_models <- function(data, formula, family, args = list()) {
  # Lock fields we control to avoid accidental overrides
  args$formula <- NULL; args$data <- NULL; args$family <- NULL
  # An error of mgcv::gam() is re-signalled with the class
  # "lavdiag_gam_fit_error" and mgcv's message, so that item_data() can tell a
  # GAM that could not be estimated (reported per item, see .gam_fit_warning())
  # from an error in lavDiag's own code (not caught).
  tryCatch(
    do.call(mgcv::gam, c(list(formula = formula, data = data, family = family), args)),
    error = function(e) {
      stop(structure(
        class = c("lavdiag_gam_fit_error", "error", "condition"),
        list(message = conditionMessage(e), call = NULL)
      ))
    }
  )
}

# Text of the warning of item_data() about items whose GAM could not be fitted.
# `failed` is a list with one element per item and group: list(j = item,
# group = group label or NULL, message = mgcv's error message(s)) and, with
# plausible values (`n_draws` not NULL), n_failed = number of draws in which
# the GAM failed.
.gam_fit_warning <- function(failed, n_draws = NULL) {
  what <- vapply(failed, function(f) {
    where <- if (is.null(f$group)) "" else sprintf(", group %s", f$group)
    msg   <- paste(unique(f$message), collapse = " / ")
    if (is.null(n_draws)) {
      sprintf("%s%s (mgcv: %s)", f$j, where, msg)
    } else {
      sprintf("%s%s (%d of %d draws; mgcv: %s)", f$j, where, as.integer(f$n_failed),
              as.integer(n_draws), msg)
    }
  }, character(1L))
  consequence <- if (is.null(n_draws)) {
    "The empirical curve and the agreement metrics of these items are NA. "
  } else {
    paste0("The empirical curve and the agreement metrics of these items are pooled ",
           "over the other draws, and NA where the GAM failed in all draws. ")
  }
  sprintf(paste0(
    "item_data(): the GAM of the empirical curve could not be fitted for: %s. ",
    consequence,
    "A common cause is that the ", if (is.null(n_draws)) "factor scores" else "scores",
    " separate the response categories ",
    "of the item (almost) perfectly, as for an item that dominates its factor: ",
    "the fitted curve would be a step function, which has no finite estimate."),
    paste(what, collapse = "; "))
}


.predict_gam_cols <- function(dat, fit, prefixes, suffix, level = 0.95) {
  # Predict on LINK scale to get valid SEs, then transform to RESPONSE via linkinv
  pr <- stats::predict(fit, newdata = dat, type = "link", se.fit = TRUE)
  inv <- fit$family$linkinv
  z  <- stats::qnorm(1 - (1 - level)/2)
  mu_resp  <- inv(pr$fit)
  lwr_resp <- inv(pr$fit - z * pr$se.fit)
  upr_resp <- inv(pr$fit + z * pr$se.fit)
  out <- list(
    stats::setNames(list(as.numeric(mu_resp)),  paste0(prefixes[1], suffix)),
    stats::setNames(list(as.numeric(lwr_resp)), paste0(prefixes[2], suffix)),
    stats::setNames(list(as.numeric(upr_resp)), paste0(prefixes[3], suffix))
  )
  as.data.frame(out)
}

# -- Separation check of a fitted categorical GAM -----------------------------
# When the factor scores (almost) determine the responses to an item, the
# ordered-categorical or logistic GAM is (close to) a step function and gives
# the observed category of most cases a probability of 1. With complete
# separation it has no finite estimate: mgcv sometimes stops (see
# .fit_gam_models()) and sometimes reports convergence at huge coefficients.
# With a few cases out of order the estimate is finite but very steep. This
# is the situation of the stats::glm.fit() warning
# "fitted probabilities numerically 0 or 1 occurred". That warning fires for
# a single such case, which also happens in the tails of a well-estimated
# curve of a discriminating item, so lavDiag uses the share of cases instead.
#
# Returns the share of cases whose observed category has a fitted probability
# above 1 - eps, for mgcv::ocat() and binomial fits; NA for other families.
# item_data() warns when the share exceeds .gam_separation_share. Both numbers
# are lavDiag's rule of thumb, not a published criterion: in the package's test
# models, step-like fits (linear predictors beyond +-40) had shares of 0.73
# to 1 and the other fits 0 to 0.24.
.gam_separation_share <- 0.5

.gam_separation <- function(fit, eps = 1e-8) {
  if (is.null(fit) || !inherits(fit, "gam")) return(NA_real_)
  fam <- fit$family
  y   <- as.numeric(fit$y)
  if (is.function(fam$getTheta) && grepl("^Ordered Categorical", fam$family)) {
    P <- stats::predict(fit, type = "response")
    if (!is.matrix(P) || !all(y %in% seq_len(ncol(P)))) return(NA_real_)
    p <- P[cbind(seq_along(y), y)]
  } else if (identical(fam$family, "binomial") && all(y %in% c(0, 1))) {
    mu <- as.numeric(fit$fitted.values)
    p  <- ifelse(y == 1, mu, 1 - mu)
  } else {
    return(NA_real_)
  }
  mean(p > 1 - eps)
}

# Text of the warning of item_data() about such fits. `separated` is a list
# with one element per item and group: list(j = item, group = group label or
# NULL, share = .gam_separation()) and, with plausible values (`n_draws` not
# NULL), n_sep = number of draws above the share (`share` is then their mean).
.gam_separation_warning <- function(separated, n_draws = NULL) {
  what <- vapply(separated, function(f) {
    where <- if (is.null(f$group)) "" else sprintf(", group %s", f$group)
    if (is.null(n_draws)) {
      sprintf("%s%s (%.0f%% of cases)", f$j, where, 100 * f$share)
    } else {
      sprintf("%s%s (%.0f%% of cases in %d of %d draws)", f$j, where, 100 * f$share,
              as.integer(f$n_sep), as.integer(n_draws))
    }
  }, character(1L))
  sprintf(paste0(
    "item_data(): the factor scores (almost) determine the responses to: %s. ",
    "The GAM of these items gives the observed category a fitted probability ",
    "of 1 (within 1e-08) for more than half of the cases (share in parentheses): ",
    "the empirical curve is close to a step function. With complete separation ",
    "the GAM has no finite estimate, and the curve between the steps and its CI ",
    "are arbitrary. This happens for an item that dominates its factor and for ",
    "factors with few categorical items; the factor scores then mostly reflect ",
    "the item itself, so the agreement of the empirical and the model-based ",
    "curve says little about model fit."),
    paste(what, collapse = "; "))
}

# -- GAM formula of an item --------------------------------------------------
# y_resp ~ s(lv1) + s(lv2) + ... over the latent variables in `lats`, with the
# basis dimension of each smooth limited by the number of distinct factor
# scores in `data`. mgcv's 1-D thin-plate smooth has k = M + 8 = 10 by default
# and at least M + 1 = 3, where M = 2 is the dimension of its null space
# (mgcv:::smooth.construct.tp.smooth.spec(); see also ?mgcv::choose.k), and
# mgcv stops with "A term has fewer unique covariate combinations than
# specified maximum degrees of freedom" when a covariate has fewer than k
# distinct values. Factor scores take few distinct values when a factor has
# few categorical items (three binary items: 2^3 = 8 response patterns), so:
#   >= k_max distinct values: s(lv)            (mgcv default, as before)
#   3 .. k_max - 1:          s(lv, k = n)      (largest basis mgcv accepts)
#   <= 2:                    lv                (linear term; no smooth possible)
.gam_formula <- function(data, lats, k_max = 10L) {
  terms <- vapply(lats, function(lv) {
    n_u <- length(unique(data[[lv]][is.finite(data[[lv]])]))
    if (n_u >= k_max) {
      sprintf("s(%s)", lv)
    } else if (n_u >= 3L) {
      sprintf("s(%s, k = %d)", lv, n_u)
    } else {
      lv
    }
  }, character(1L))
  stats::as.formula(paste("y_resp ~", paste(terms, collapse = " + ")))
}

# -- Helpers used in empirical curves ---------------------------------------
.rescale_01 <- function(x) {
  r <- range(x, na.rm = TRUE, finite = TRUE)
  if (!is.finite(r[1]) || !is.finite(r[2]) || r[2] == r[1]) return(rep(0.5, length(x)))
  (x - r[1]) / (r[2] - r[1])
}

.sv01 <- function(y01) {
  n <- sum(!is.na(y01))
  if (n <= 1L) return(y01)
  ((y01 * (n - 1)) + 0.5) / n
}

.clamp01 <- function(p, eps = 1e-6) pmin(pmax(p, eps), 1 - eps)

.linkinv_fun <- function(fam) if (!is.null(fam$linkinv)) fam$linkinv else stop("Family lacks linkinv.")


# -- Binary items under "ocat" -----------------------------------------------
# mgcv::ocat() fixes the first cut point at -1 and estimates the other R - 2
# (see ?mgcv::ocat). With R = 2 categories nothing is left to estimate and
# mgcv::gam() stops with "not enough finite derivatives". For two categories
# the ocat model is P(y = 2 | eta) = plogis(eta + 1), a logistic regression
# whose intercept absorbs the fixed cut point, so item_data() fits items with
# two observed categories with binomial(link = "logit") instead: the same
# model under another parameterization of the (unpenalized) intercept.

# Fit the logistic GAM of a two-category item and predict it for `newdata`.
# `y_code` holds category codes (indices into `values`) with exactly two
# distinct observed codes; `values` maps codes to the item's scale. Returns the
# fit, the two category values used (lower, upper), the expected item score
# and its CI, and the effective degrees of freedom.
.binary_gam_curve <- function(y_code, values, X, newdata, formula,
                              args = list(), level = 0.95) {
  codes <- sort(unique(y_code))
  if (length(codes) != 2L) stop("internal error: .binary_gam_curve() needs exactly two observed categories.")
  fit <- .fit_gam_models(
    data    = cbind(y_resp = as.integer(y_code == codes[2L]), X),
    formula = formula,
    family  = stats::binomial(link = "logit"),
    args    = args
  )
  vals <- values[codes]
  pr <- .predict_binary_cols(dat = newdata, fit = fit, values = vals,
                             prefixes = c("est", "lwr", "upr"), suffix = "",
                             level = level)
  list(fit = fit, values = vals,
       mu = pr[[1L]], lwr = pr[[2L]], upr = pr[[3L]],
       ce = sum(fit$edf, na.rm = TRUE))
}

# Expected item score of a binary-item GAM: values[1] + p * (values[2] - values[1]),
# where p = P(upper category) and its CI come from .predict_gam_cols() (interval
# on the logit scale, back-transformed). The map is increasing, so lwr <= upr.
.predict_binary_cols <- function(dat, fit, values, prefixes, suffix, level = 0.95) {
  out <- .predict_gam_cols(dat = dat, fit = fit, prefixes = prefixes,
                           suffix = suffix, level = level)
  out[] <- lapply(out, function(p) values[1L] + p * (values[2L] - values[1L]))
  out
}


.predict_ocat_ci_delta <- function(fit, newdata, level = 0.95) {
  stopifnot(inherits(fit, "gam"))

  pr <- stats::predict(fit, newdata = newdata, type = "link", se.fit = TRUE)
  eta_hat <- as.numeric(pr$fit)
  se_hat  <- pmax(0, as.numeric(pr$se.fit))
  n <- length(eta_hat)

  theta <- fit$family$getTheta(trans = TRUE)
  if (is.null(theta)) theta <- numeric(0)
  Rm1 <- length(theta)
  if (Rm1 < 1L) stop("ocat family returned empty theta; ensure R was specified when fitting.")
  R <- Rm1 + 1L

  Fcum <- function(et) {
    mat <- stats::plogis(outer(et, theta, function(e, th) th - e))
    dim(mat) <- c(length(et), Rm1)
    mat
  }
  flog <- function(et) {
    F <- Fcum(et)
    F * (1 - F)
  }
  make_probs <- function(Fc) {
    Fc <- as.matrix(Fc)
    out <- matrix(NA_real_, nrow = nrow(Fc), ncol = ncol(Fc) + 1L)
    out[, 1] <- Fc[, 1]
    if (ncol(Fc) > 1L) out[, 2:ncol(Fc)] <- Fc[, 2:ncol(Fc), drop = FALSE] - Fc[, 1:(ncol(Fc)-1L), drop = FALSE]
    out[, ncol(out)] <- 1 - Fc[, ncol(Fc)]
    rs <- rowSums(out)
    rs[!is.finite(rs) | rs <= 0] <- 1
    out / rs
  }

  P_est <- make_probs(Fcum(eta_hat))
  r_idx <- matrix(rep(seq_len(R), each = n), nrow = n)
  E_est <- rowSums(P_est * r_idx)

  z <- stats::qnorm(1 - (1 - level)/2)
  f_vals <- flog(eta_hat)
  dP1 <- -f_vals[, 1, drop = TRUE]
  dPR <-  f_vals[, ncol(f_vals), drop = TRUE]
  dPmid <- if (R > 2L) f_vals[, 1:(R-2), drop = FALSE] - f_vals[, 2:(R-1), drop = FALSE] else NULL
  dP <- matrix(0, nrow = n, ncol = R)
  dP[, 1] <- dP1
  if (!is.null(dPmid)) dP[, 2:(R-1)] <- dPmid
  dP[, R] <- dPR
  dE <- rowSums(dP * r_idx)
  se_E <- abs(dE) * se_hat
  E_lwr <- pmax(1, pmin(R, E_est - z * se_E))
  E_upr <- pmax(1, pmin(R, E_est + z * se_E))

  out <- data.frame(E_est = E_est, E_lwr = E_lwr, E_upr = E_upr)
  out
}
