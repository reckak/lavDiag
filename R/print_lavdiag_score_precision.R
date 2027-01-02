#' @rdname score_precision
#' @order 2
#' @param x Result of `score_precision()`.
#' @param ... Arguments passed on to the print method of tibbles, for example `n` for the number of
#'   rows shown.
#' @export
print.lavdiag_score_precision <- function(x, ...) {
  # The table prints as any tibble; the precision of the scores as a whole is the same for all rows of a
  # score, so it is shown once above the table.
  note <- .score_precision_note(x)
  if (length(note)) cat(note, sep = "\n")
  NextMethod()
}
