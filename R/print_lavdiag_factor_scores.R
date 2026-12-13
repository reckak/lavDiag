#' @rdname factor_scores
#' @param x An object of class `lavdiag_factor_scores` returned by
#'   `factor_scores()`.
#' @export
print.lavdiag_factor_scores <- function(x, ...) {
  # The table prints as any tibble; the number of re-scored cases is the same
  # for every row, so it is shown once above the table instead of in a column.
  note <- .fs_note(attr(x, "lavdiag_fs_meta", exact = TRUE))
  if (length(note)) cat(note, sep = "\n")
  NextMethod()
}
