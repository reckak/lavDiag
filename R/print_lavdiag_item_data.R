#' @rdname item_data
#' @param x An object of class `lavdiag_item_data` returned by `item_data()`.
#' @param ... Further arguments passed to [print()] for each element, for
#'   example `n` for the number of tibble rows shown.
#' @export
print.lavdiag_item_data <- function(x, ...) {
  # Print the elements one by one, as print.default() prints a list, but
  # without the attribute lavdiag_item_meta. Passing `...` to print.default()
  # of the whole list would not work: it partially matches `n` to `na.print`.
  for (nm in names(x)) {
    el <- x[[nm]]
    cat("$", nm, "\n", sep = "")
    if (is.null(el)) cat("NULL\n") else print(el, ...)
    cat("\n")
  }
  if (!is.null(attr(x, "lavdiag_item_meta", exact = TRUE))) {
    cat("Metadata for item_plot(): attr(x, \"lavdiag_item_meta\")\n")
  }
  invisible(x)
}
