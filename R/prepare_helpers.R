# Internal helpers of the branches of prepare() (.prepare_continuous(),
# .prepare_ordinal()).

#' Check the argument `grid_range` of prepare()
#'
#' `grid_range` fixes the range of the latent grid for some (group, latent
#' variable) blocks: a data frame with one row per block and the columns
#' `.gid` (group number, 1, 2, ... in lavaan's group order), `.latent_var`
#' (name of the latent variable), `lower` and `upper` (finite, `lower <
#' upper`). Blocks without a row keep the range of the factor scores in
#' `data`. item_data(scores = "pv") passes the intersection of the ranges of
#' the draws of plausible values.
#'
#' @param grid_range `NULL` or such a data frame.
#' @param n_groups Number of groups of the model.
#' @param latent_names Names of the latent variables.
#' @return `grid_range` as a plain data frame (`.gid` integer, `.latent_var`
#'   character), or `NULL`.
#' @noRd
#' @keywords internal
.check_grid_range <- function(grid_range, n_groups, latent_names) {
  if (is.null(grid_range)) return(NULL)
  cols <- c(".gid", ".latent_var", "lower", "upper")
  if (!is.data.frame(grid_range) || !all(cols %in% names(grid_range))) {
    rlang::abort(paste0(
      "`grid_range` must be a data frame with the columns ",
      paste0("`", cols, "`", collapse = ", "), "."
    ))
  }
  gr <- data.frame(
    .gid        = grid_range[[".gid"]],
    .latent_var = as.character(grid_range[[".latent_var"]]),
    lower       = grid_range[["lower"]],
    upper       = grid_range[["upper"]],
    stringsAsFactors = FALSE
  )
  if (!is.numeric(gr$.gid) || anyNA(gr$.gid) || any(gr$.gid != round(gr$.gid)) ||
      any(gr$.gid < 1 | gr$.gid > n_groups)) {
    rlang::abort(sprintf("`grid_range$.gid` must hold group numbers from 1 to %d.", n_groups))
  }
  gr$.gid <- as.integer(gr$.gid)
  bad <- setdiff(gr$.latent_var, latent_names)
  if (anyNA(gr$.latent_var) || length(bad)) {
    rlang::abort(paste0(
      "`grid_range$.latent_var` must hold latent variables of the model; not: ",
      paste(unique(bad), collapse = ", "), "."
    ))
  }
  if (!is.numeric(gr$lower) || !is.numeric(gr$upper) ||
      any(!is.finite(gr$lower) | !is.finite(gr$upper)) || any(gr$lower >= gr$upper)) {
    rlang::abort("`grid_range$lower` and `grid_range$upper` must be finite numbers with lower < upper.")
  }
  if (anyDuplicated(gr[c(".gid", ".latent_var")])) {
    rlang::abort("`grid_range` has more than one row for a group and latent variable.")
  }
  gr
}

#' Range of the latent grid of one (group, latent variable) block
#'
#' @param grid_range Checked `grid_range` (`.check_grid_range()`) or `NULL`.
#' @param g Group number.
#' @param kname Latent variable.
#' @param default Range used when `grid_range` has no row for the block.
#' @return Numeric vector `c(lower, upper)`.
#' @noRd
#' @keywords internal
.grid_range_of <- function(grid_range, g, kname, default) {
  if (is.null(grid_range)) return(default)
  i <- which(grid_range$.gid == g & grid_range$.latent_var == kname)
  if (!length(i)) return(default)
  c(grid_range$lower[i], grid_range$upper[i])
}
