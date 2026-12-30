#' Residual correlations (Bentler or other types) as a tidy tibble
#'
#' Creates a tidy tibble of residual **correlations** from a fitted \code{lavaan}
#' model, including standard errors, z-statistics and p-values when available. Supports
#' single- and multi-group models and allows selection of the type of residual:
#' correlations in the sense of Bentler or of Bollen, or residual covariances.
#'
#' @param fit A fitted \code{lavaan} object.
#' @param type Character; the type of residual, passed on to
#'   \code{\link[lavaan]{lavResiduals}}. One of
#'   \describe{
#'     \item{\code{"cor.bentler"}}{(default) Residual correlations in the sense of
#'       Bentler: the observed and the model-implied covariance matrix are both
#'       divided by the observed standard deviations, and then subtracted.}
#'     \item{\code{"cor.bollen"}}{Residual correlations in the sense of Bollen: each
#'       of the two matrices is turned into a correlation matrix of its own, and
#'       then they are subtracted.}
#'     \item{\code{"cor"}}{The short name of lavaan: \code{"cor.bollen"}, or
#'       \code{"cor.bentler"} for a model fitted with \code{mimic = "EQS"}.}
#'     \item{\code{"raw"}}{Residual covariances: the observed minus the
#'       model-implied covariances, in the units of the variables.}
#'   }
#'   See \strong{Types of residuals} below.
#' @param p_adjust Character; the correction of the p-values for multiple testing in the
#'   column \code{p_adjusted}, one of the methods of \code{\link[stats]{p.adjust}}:
#'   \code{"holm"} (default), \code{"hochberg"}, \code{"hommel"},
#'   \code{"bonferroni"}, \code{"BH"}, \code{"BY"}, \code{"fdr"} (the same as
#'   \code{"BH"}) or \code{"none"}. In multi-group models each group is corrected
#'   separately. See \strong{p-values} below.
#'
#' @details
#' Internally uses \code{lavaan::lavResiduals(type = type, se = TRUE, summary = FALSE)}.
#' The summary statistics that \code{lavResiduals()} computes by default are not part of
#' the result and take much time for large models.
#' For multi-group models, a \code{group} column is added (using
#' \code{lavaan::lavInspect(fit, "group.label")} when available).
#'
#' \strong{Types of residuals}
#'
#' The types are those of \code{\link[lavaan]{lavResiduals}}, whose help page
#' defines them. The two kinds of residual correlations are equal if the model
#' reproduces the observed variances. They differ if it does not, for example
#' with equality constraints on the residual variances or with
#' \code{missing = "ml"}. For ordinal variables lavaan analyses correlations,
#' and for a model with ordinal variables only the three types give the same
#' values.
#'
#' The column of the residuals is called \code{cor} for every type, also for
#' the residual covariances of \code{type = "raw"}.
#'
#' \code{"cor.sample"}, \code{"cov"} and \code{"cov.sample"}, which earlier
#' versions of lavDiag listed, are not types of lavaan and never worked. They
#' are now an error of lavDiag; use \code{"raw"} for residual covariances.
#'
#' \strong{Models with covariates}
#'
#' Models fitted with \code{conditional.x = TRUE} are not supported here, nor in
#' \code{\link{resid_corrplot}}, \code{\link{resid_qq}}, \code{\link{hopper_plot}} and
#' \code{\link{resid_reference}}. This is the default of lavaan for models with ordinal items
#' and exogenous covariates, for example \code{f =~ y1 + y2 + y3} with \code{f ~ age}. Refit such
#' a model with \code{conditional.x = FALSE}. The covariates then belong to the analyzed
#' variables:
#' \itemize{
#'   \item The residuals include the pairs of an item and a covariate. A large one can point to
#'         a direct effect of the covariate on the item.
#'   \item The estimates can differ slightly from those with \code{conditional.x = TRUE}. For
#'         ordinal items lavaan then also estimates the means and variances of the covariates.
#'   \item For a covariate with two values, lavaan can warn that the covariance matrix of the
#'         estimated parameters is not positive definite. The reason is that the variance of
#'         such a covariate follows from its mean.
#' }
#'
#' \strong{p-values}
#'
#' \code{p_value} is the two-sided p-value of \code{z} under the standard normal
#' distribution, \code{2 * pnorm(-abs(z))}. It tests the hypothesis that the residual of
#' this one pair is zero in the population. \code{p_adjusted} is the same p-value after the
#' correction \code{p_adjust} for the number of pairs.
#' \itemize{
#'   \item The default, the method of Holm, controls the probability of at least one false
#'         rejection, also for dependent tests such as these, and rejects whatever
#'         Bonferroni rejects. \code{"BH"} controls the expected share of false
#'         rejections instead, which is less strict.
#'   \item In a multi-group model the correction is made within each group, for the number
#'         of pairs in that group. The error rate therefore holds for each group, not for
#'         all groups together. For a joint test of all groups see
#'         \code{\link{resid_reference}}.
#'   \item Pairs whose residual is zero by construction, for example with a free residual
#'         covariance under WLSMV, have p-values of practically 1. They count as tests, so
#'         they make the correction slightly stricter than necessary.
#'   \item The p-values are only as good as the standard errors of lavaan. For
#'         heavy-tailed data and a model fitted with plain ML, the standard errors assume
#'         normal data and the p-values can be far too small; use a robust estimator such
#'         as \code{"MLR"}.
#'   \item A small p-value says that a residual is not zero, not that it is large. In large
#'         samples negligible residuals are significant too, so look at \code{abs_cor} as
#'         well.
#' }
#'
#' \strong{Duplicate removal & ordering}
#' \itemize{
#'   \item Residual correlations are first obtained as (group-wise) symmetric matrices.
#'   \item Only the \emph{upper triangle without the diagonal} is kept, using a logic
#'         equivalent to \code{mat[upper.tri(mat, diag = FALSE)]}.
#'   \item Variable pairs are created via \code{v1 <- pmin(i, j)}, \code{v2 <- pmax(i, j)}
#'         so that each pair appears once regardless of original order.
#'   \item A human-readable \code{pair} label is created as \code{paste0(v1, "-", v2)}.
#'   \item The rows are sorted by decreasing \code{abs_cor}, so the largest
#'         residuals come first. In multi-group models they are sorted by
#'         \code{group} first (the labels in alphabetical order, which need not be
#'         the order of the groups in the model) and by decreasing \code{abs_cor}
#'         within each group.
#' }
#'
#' @return
#' A tibble with columns:
#' \itemize{
#'   \item \code{v1}, \code{v2} – variable names in the pair
#'   \item \code{pair} – canonical pair label \code{"v1-v2"} with alphabetical ordering via \code{pmin/pmax}
#'   \item \code{cor} – the residual: a residual correlation, or a residual
#'         covariance for \code{type = "raw"}
#'   \item \code{abs_cor} – absolute value of \code{cor}
#'   \item \code{se} – standard error (if available from lavaan)
#'   \item \code{z} – z-statistic (if available)
#'   \item \code{p_value} – two-sided p-value of \code{z} (if available), not corrected
#'   \item \code{p_adjusted} – p-value corrected for multiple testing by the method
#'         \code{p_adjust}, within each group (if \code{z} is available)
#'   \item \code{group} – group label (multi-group models only)
#' }
#'
#' @seealso
#' \code{\link{resid_corrplot}}, \code{\link{hopper_plot}}, \code{\link{resid_qq}}
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939)
#' resid_cor(fit)
#' resid_cor(fit, type = "cor.bollen")  # each matrix scaled by its own variances
#' resid_cor(fit, type = "raw")         # residual covariances
#'
#' # Pairs with a residual that differs from zero, corrected for multiple testing (Holm)
#' r <- resid_cor(fit)
#' r[r$p_adjusted < 0.05, c("pair", "cor", "z", "p_value", "p_adjusted")]
#' resid_cor(fit, p_adjust = "BH")      # false discovery rate instead
#'
#' # Multi-group example (group by school)
#' fit_mg <- lavaan::cfa(
#'   HS.model,
#'   data  = lavaan::HolzingerSwineford1939,
#'   group = "school"
#' )
#' rc <- resid_cor(fit_mg, type = "cor.bentler")
#' head(rc)
#'
#' @export
resid_cor <- function(
    fit,
    type = c("cor.bentler", "cor.bollen", "cor", "raw"),
    p_adjust = "holm") {

  .assert_lavaan_fit(fit)
  type <- .resid_type(type)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  .resid_cor_p_values(.resid_cor_table(fit, type), p_adjust)
}

#' Add p-values to the table of residuals
#'
#' @param x The tibble of `.resid_cor_table()`, with the column `group` in multi-group models.
#' @param p_adjust One of `stats::p.adjust.methods`; applied within each group.
#' @return `x` with the columns `p_value` and `p_adjusted` after `z`; `x` unchanged if it has
#'   no column `z`.
#' @keywords internal
#' @noRd
.resid_cor_p_values <- function(x, p_adjust) {
  if (!"z" %in% names(x)) return(x)
  p     <- 2 * stats::pnorm(-abs(x$z))
  group <- if ("group" %in% names(x)) x$group else rep(1L, nrow(x))
  dplyr::mutate(x, p_value = p, p_adjusted = .p_adjust_by_group(p, group, p_adjust), .after = "z")
}
