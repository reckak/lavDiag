#' Prettify confidence intervals
#'
#' Internal utility: combine estimate and CI bounds into a single formatted string.
#'
#' @param est Numeric vector of point estimates.
#' @param lower Numeric vector of lower bounds.
#' @param upper Numeric vector of upper bounds.
#' @param digits Number of decimal places.
#' @return Character vector of formatted intervals (e.g., `"0.25 [0.10, 0.40]"`).
#' @noRd
#' @keywords internal
.ci <- function(est, lower, upper, digits = 2L) {
  if (!is.numeric(est) || !is.numeric(lower) || !is.numeric(upper)) {
    stop("`est`, `lower`, and `upper` must all be numeric vectors")
  }
  if (!(length(est) == length(lower) && length(est) == length(upper))) {
    stop("`est`, `lower`, and `upper` must have the same length")
  }

  out <- character(length(est))
  na_idx <- is.na(est) | is.na(lower) | is.na(upper)

  out[!na_idx] <- paste0(
    .fnum(est[!na_idx], digits),
    " [",
    .fnum(lower[!na_idx], digits),
    ", ",
    .fnum(upper[!na_idx], digits),
    "]"
  )
  out[na_idx] <- NA_character_

  out
}
