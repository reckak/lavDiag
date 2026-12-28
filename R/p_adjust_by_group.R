#' Correct p-values for multiple testing within each group
#'
#' @param p Numeric vector of p-values; `NA` is not counted as a test.
#' @param group Vector of the same length: the group of each p-value.
#' @param method One of `stats::p.adjust.methods`.
#' @return Numeric vector of corrected p-values in the order of `p`.
#' @keywords internal
#' @noRd
.p_adjust_by_group <- function(p, group, method) {
  stats::ave(p, group, FUN = function(p_g) stats::p.adjust(p_g, method = method))
}
