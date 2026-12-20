#' @rdname plausible_values
#' @export
print.lavdiag_plausible_values <- function(x, ...) {
  # The table prints as any tibble; the numbers of draws and cases and the
  # sampler settings hold for the whole table, so they are shown once above it.
  note <- .pv_note(x)
  if (length(note)) cat(note, sep = "\n")
  NextMethod()
}
