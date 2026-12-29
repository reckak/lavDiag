#' Generate abbreviated node labels
#'
#' Internal utility to create compact labels for nodes (observed vs latent).
#'
#' @param x Character vector of variable names.
#' @param latent Logical; if TRUE, abbreviate more and do not pad (their nodes have a fixed size).
#' @return Character vector of abbreviated labels, padded for observed variables.
#' @noRd
#' @keywords internal
#' @importFrom stringr str_pad
.generate_node_labels <- function(x, latent = FALSE) {
  if (!is.character(x)) {
    x <- as.character(x)
  }

  if (latent) {
    unname(abbreviate(x, minlength = 3L, strict = TRUE))
  } else {
    lab <- abbreviate(x, minlength = 6L, strict = TRUE)
    stringr::str_pad(lab, side = "both", width = 8L)
  }
}
