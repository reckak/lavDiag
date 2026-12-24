#' Residual correlations (Bentler or other types) as a tidy tibble
#'
#' Creates a tidy tibble of residual **correlations** from a fitted \code{lavaan}
#' model, including standard errors and z-statistics when available. Supports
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
    type = c("cor.bentler", "cor.bollen", "cor", "raw")) {

  .assert_lavaan_fit(fit)
  type <- .resid_type(type)
  .resid_cor_table(fit, type)
}
