#' Plausible values of the latent variables of a lavaan model
#'
#' Draws plausible values: random draws from the posterior distribution of the
#' latent variables given each case's observed responses, with the model
#' parameters fixed at their estimates. They are returned, with the observed
#' variables, in the layout of [factor_scores()], one block of rows per draw.
#' Works for continuous, ordinal and mixed indicators, one group or several,
#' the `"delta"` and `"theta"` parameterizations, and missing data.
#'
#' @section Why plausible values:
#' Plausible values (Mislevy, 1991) are drawn from \eqn{p(\eta \mid y)}{p(eta | y)}
#' for the observed responses \eqn{y}{y}, and
#' \eqn{p(y)\,p(\eta \mid y) = p(\eta, y)}{p(y) p(eta | y) = p(eta, y)}. Under a
#' correct model, a plausible value and the responses of a case therefore
#' have the same joint distribution as the latent value and the responses:
#' given the plausible value, the responses follow the model's distribution
#' given \eqn{\eta}{eta} equal to it. A point score is a fixed function of
#' the responses and has no such property (empirical Bayes scores, for
#' example, are shrunk towards the mean), and in short ordinal scales it
#' takes only a few distinct values. Plotted against plausible values, the
#' responses scatter around the model-implied item curve when the model
#' holds, which makes them suitable for diagnostics of item curves. Analyze
#' each draw separately: the mean of the draws of a case approximates its
#' posterior mean (EAP score), a point score again.
#'
#' @section Method:
#' The model of each group is lavaan's measurement model: latent responses
#' \eqn{y^* = \nu + \Lambda\eta + \varepsilon}{y* = nu + Lambda eta + eps},
#' \eqn{\varepsilon \sim N(0, \Theta)}{eps ~ N(0, Theta)}, with the prior
#' \eqn{\eta \sim N(\alpha, \Phi)}{eta ~ N(alpha, Phi)} given by the
#' model-implied means and covariances of the latent variables
#' (`lavaan::lavInspect(fit, "mean.lv")`, `"cov.lv"`), so latent regressions
#' and higher-order factors are taken into account. A continuous item is
#' observed as \eqn{y = y^*}{y = y*}; an ordinal item with thresholds
#' \eqn{\tau}{tau} falls into category \eqn{c} when
#' \eqn{\tau_{c-1} < y^* \le \tau_c}{tau_{c-1} < y* <= tau_c}. The parameters
#' come from `lavaan::lavInspect(fit, "est")`. Without a mean structure
#' (continuous indicators and `meanstructure = FALSE`), the sample means of
#' the indicators serve as intercepts, as in [lavaan::lavPredict()].
#'
#' Given \eqn{y^*}{y*}, the posterior of \eqn{\eta}{eta} is normal with
#' covariance matrix
#' \eqn{V = (\Phi^{-1} + \Lambda'\Theta^{-1}\Lambda)^{-1}}{V = (Phi^-1 + Lambda' Theta^-1 Lambda)^-1}
#' and mean
#' \eqn{V(\Phi^{-1}\alpha + \Lambda'\Theta^{-1}(y^* - \nu))}{V (Phi^-1 alpha + Lambda' Theta^-1 (y* - nu))};
#' these are the regression factor scores and their standard errors of
#' `lavaan::lavPredict(method = "regression", se = "standard")`.
#'
#' * **Continuous indicators only.** \eqn{y^*}{y*} is observed, so each
#'   plausible value is an independent draw from this normal posterior (for a
#'   case with missing values, given its observed indicators). No Markov
#'   chain is needed; `burnin` and `thin` are not used.
#' * **Ordinal or mixed indicators.** A Gibbs sampler with data augmentation
#'   (Albert & Chib, 1993) alternates between drawing \eqn{y^*}{y*} given
#'   \eqn{\eta}{eta} and the responses (normal, truncated to the interval of
#'   the observed category; not truncated for missing responses; fixed at the
#'   observed value for continuous items) and drawing \eqn{\eta}{eta} from the
#'   normal posterior above. One chain is run per group for all cases at
#'   once, started from a draw of the prior. The first `burnin` iterations are
#'   discarded; then the state after every `thin` iterations is kept until
#'   `n_draws` states are kept.
#'   Residual covariances between indicators are handled by drawing the
#'   latent responses item by item from their conditional distributions.
#'
#' The model parameters are treated as known, as in the standard errors of
#' factor scores in lavaan, so the uncertainty of the estimates is not
#' included in the draws. Cases with every indicator missing get `NA` in all
#' draws.
#'
#' The chain mixes more slowly the more strongly the categorical items
#' discriminate. In simulated data with six binary items (standardized
#' loadings from 0.45 to 0.94, 500 cases), the autocorrelation of
#' consecutive iterations reached 0.9 for single cases (0.66 pooled over the
#' cases), while at lag 30 (the default `thin`) it was at the level of Monte
#' Carlo noise. For items with very high loadings, a larger `thin` is
#' advisable.
#'
#' @section Unsupported models:
#' Errors are raised for multilevel models; models with exogenous observed
#' covariates (`lavaan::lavNames(fit, "ov.x")`) or `conditional.x = TRUE`;
#' formative or composite latent variables (`<~`); observed variables that
#' enter a regression (lavaan represents them by phantom latent variables,
#' e.g. for `x1 ~ x4`); residual covariance matrices of the indicators or
#' model-implied covariance matrices of the latent variables that are not
#' positive definite (Heywood cases); and models fitted to summary statistics
#' only, which have no data to condition on.
#'
#' @param fit A fitted `lavaan` model object with at least one latent
#'   variable, fitted to raw data. See *Unsupported models*.
#' @param n_draws Single whole number, at least 1 (default 5); the number of
#'   plausible values per case.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the
#'   current state of R's random number generator. With a number, the draws
#'   are made with `withr::with_seed(seed, ...)`: they are reproducible and
#'   the random number generator of the session is left as it was.
#' @param burnin Single whole number, at least 0 (default 100); iterations of
#'   the Gibbs sampler discarded before the first draw is kept. Not used for
#'   models with continuous indicators only.
#' @param thin Single whole number, at least 1 (default 30); iterations of the
#'   Gibbs sampler between two kept draws. Not used for models with
#'   continuous indicators only.
#' @param info Optional output of [model_info()] for `fit`, to avoid computing
#'   it again.
#' @param x An object of class `lavdiag_plausible_values` returned by
#'   `plausible_values()`.
#' @param ... In `print()`: arguments passed on to the print method of
#'   tibbles, for example `n` for the number of rows shown.
#'
#' @return
#' A tibble of class `lavdiag_plausible_values` with `n_draws` rows per case
#' used to fit the model: all cases of draw 1, then all cases of draw 2, and
#' so on. Within a draw, the cases are in the order of [factor_scores()] (the
#' groups of a multi-group model one after another, in the order of the
#' model). The columns, in this order:
#'
#' * `.rid` (integer): row number of the case in the data the model was fitted
#'   to (`lavInspect(fit, "case.idx")`);
#' * `.gid` (integer) and `.group` (character): group number and label;
#'   `.group` is `NA` for single-group models;
#' * `.draw` (integer): number of the draw, 1 to `n_draws`;
#' * one column per latent variable with its plausible values (double);
#' * the observed variables of the model (double), repeated in every draw.
#'   Ordinal indicators are on the numeric values of their categories, as in
#'   [factor_scores()] (`model_info(fit)$ov_ordinal_scores`).
#'
#' The attribute `lavdiag_pv_meta`, read with `attr(x, "lavdiag_pv_meta")`,
#' is a list with `n_draws`, `burnin` and `thin` (the settings used; `burnin`
#' and `thin` are `NA` for models with continuous indicators only, which need
#' no chain), `seed` (the argument; `NULL` when the session's random number
#' generator was used) and `n_rows` (the number of cases). Printing the result
#' shows the number of draws and cases above the table.
#'
#' To pass plausible values as `data` to [augment()], select one draw, e.g.
#' `augment(fit, data = pv[pv$.draw == 1, ])`; a table with several draws is
#' refused there.
#'
#' @references
#' Albert, J. H., & Chib, S. (1993). Bayesian analysis of binary and
#' polychotomous response data. *Journal of the American Statistical
#' Association, 88*(422), 669-679. \doi{10.1080/01621459.1993.10476321}
#'
#' Mislevy, R. J. (1991). Randomization-based inference about latent
#' variables from complex samples. *Psychometrika, 56*(2), 177-196.
#' \doi{10.1007/BF02294457}
#'
#' @seealso [factor_scores()], [lavaan::lavPredict()]
#'
#' @examples
#' HS.model <- 'visual  =~ x1 + x2 + x3
#'              textual =~ x4 + x5 + x6
#'              speed   =~ x7 + x8 + x9'
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' pv <- plausible_values(fit, n_draws = 5, seed = 1)
#' pv
#'
#' # One draw can be passed on as factor scores
#' aug <- augment(fit, data = pv[pv$.draw == 1, ])
#'
#' \donttest{
#' # Ordinal indicators: x1-x9 cut into three ordered categories
#' HS_ord <- lavaan::HolzingerSwineford1939
#' for (v in paste0("x", 1:9)) {
#'   br <- unique(stats::quantile(HS_ord[[v]], c(0, 1/3, 2/3, 1)))
#'   HS_ord[[v]] <- cut(HS_ord[[v]], breaks = br, include.lowest = TRUE, labels = FALSE)
#' }
#' fit_ord <- lavaan::cfa(HS.model, data = HS_ord, ordered = paste0("x", 1:9),
#'                        estimator = "WLSMV")
#' pv_ord <- plausible_values(fit_ord, n_draws = 5, seed = 1)
#' pv_ord
#' attr(pv_ord, "lavdiag_pv_meta")
#' }
#' @export
plausible_values <- function(fit,
                             n_draws = 5L,
                             seed    = NULL,
                             burnin  = 100L,
                             thin    = 30L,
                             info    = NULL) {
  # -- Arguments ---------------------------------------------------------------
  .assert_lavaan_fit(fit, require_latent = TRUE)
  is_whole <- function(x, min) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
      x >= min && x <= .Machine$integer.max
  }
  if (!is_whole(n_draws, 1)) rlang::abort("`n_draws` must be a single whole number of at least 1.")
  if (!is_whole(burnin, 0))  rlang::abort("`burnin` must be a single whole number of at least 0.")
  if (!is_whole(thin, 1))    rlang::abort("`thin` must be a single whole number of at least 1.")
  if (!is.null(seed) && !(is.numeric(seed) && is_whole(abs(seed), 0))) {
    rlang::abort("`seed` must be NULL or a single whole number.")
  }
  n_draws <- as.integer(n_draws)
  burnin  <- as.integer(burnin)
  thin    <- as.integer(thin)

  # -- Model and data ----------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  lv <- info$latent_variables
  if (!length(lv)) rlang::abort("No latent variables detected in `fit`.")
  est <- .pv_est_list(fit)
  .pv_check_model(fit, info, est)

  dat_raw <- tryCatch(
    lavaan::lavInspect(fit, "data"),
    error = function(e) {
      rlang::abort(paste0(
        "plausible_values() needs the raw data of the model, and lavInspect(fit, \"data\") ",
        "failed. Models fitted to summary statistics are not supported."
      ), parent = e)
    }
  )
  dat_l    <- lapply(.fs_as_list(dat_raw), .fs_plain_matrix)
  rid_l    <- .fs_as_list(lavaan::lavInspect(fit, "case.idx"))
  mean_l   <- .fs_as_list(lavaan::lavInspect(fit, "mean.lv"))
  cov_l    <- .fs_as_list(lavaan::lavInspect(fit, "cov.lv"))
  n_groups <- length(dat_l)
  n_rows   <- vapply(dat_l, nrow, integer(1))
  is_mg    <- n_groups > 1L
  labels   <- if (is_mg) info$group_labels else NULL
  if (is_mg && length(labels) != n_groups) {
    rlang::abort("The groups of the model could not be identified (group labels missing).")
  }
  if (length(rid_l) != n_groups || any(lengths(rid_l) != n_rows)) {
    rlang::abort("lavInspect(fit, \"case.idx\") does not match the data of the model.")
  }
  if (length(est) != n_groups || length(mean_l) != n_groups || length(cov_l) != n_groups) {
    rlang::abort("The parameter estimates of the model do not match its groups.")
  }

  # Measurement model and latent moments of each group (checks them, too)
  par_l <- lapply(seq_len(n_groups), function(g) {
    where <- if (is_mg) paste0(" in group '", labels[g], "'") else ""
    .pv_group_params(est[[g]], mean_l[[g]], cov_l[[g]], dat_l[[g]],
                     ov_ord = info$ov_ordinal, lv = lv, where = where)
  })

  # -- Draws -------------------------------------------------------------------
  # Continuous indicators only: exact draws, no chain
  chain <- length(info$ov_ordinal) > 0L
  draw_all <- function() {
    lapply(seq_len(n_groups), function(g) {
      .pv_group_draws(dat_l[[g]], par_l[[g]], n_draws = n_draws,
                      burnin = burnin, thin = thin, chain = chain)
    })
  }
  draws <- if (is.null(seed)) draw_all() else withr::with_seed(seed, draw_all())

  # Cases x latent variables x draws, groups stacked in model order; then the
  # rows of draw 1 for all cases, draw 2, ...
  n   <- sum(n_rows)
  arr <- array(NA_real_, c(n, length(lv), n_draws))
  off <- c(0L, cumsum(n_rows))
  for (g in seq_len(n_groups)) {
    if (n_rows[g]) arr[off[g] + seq_len(n_rows[g]), , ] <- draws[[g]]
  }
  eta <- matrix(aperm(arr, c(1L, 3L, 2L)), nrow = n * n_draws, ncol = length(lv),
                dimnames = list(NULL, lv))

  # -- Output ------------------------------------------------------------------
  gid <- rep(seq_len(n_groups), times = n_rows)
  obs <- tibble::as_tibble(do.call(rbind, dat_l), .name_repair = "minimal")
  # Ordinal items: lavaan's codes 1..K back to the item's category values
  obs <- .ordinal_codes_to_scores(obs, .ordinal_scores(fit, info)[info$ov_ordinal])

  meta <- list(
    n_draws = n_draws,
    burnin  = if (chain) burnin else NA_integer_,
    thin    = if (chain) thin else NA_integer_,
    seed    = seed,
    n_rows  = as.integer(n)
  )
  .pv_finalize(
    rid     = unlist(rid_l, use.names = FALSE),
    gid     = gid,
    group   = if (is_mg) labels[gid] else rep(NA_character_, n),
    eta     = eta,
    obs     = obs,
    n_draws = n_draws,
    meta    = meta
  )
}
