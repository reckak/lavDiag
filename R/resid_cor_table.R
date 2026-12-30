#' Tidy table of the residuals of lavaan
#'
#' `summary = FALSE`: for its summary statistics, `lavaan::lavResiduals()` computes the
#' covariance matrix of all residuals once more, and nothing here reads them.
#' @param fit A fitted `lavaan` object.
#' @param type See [resid_cor()].
#' @param se `FALSE` for the residuals alone, without standard errors and z-statistics.
#'   This needs no covariance matrix of the residuals, the slow part.
#' @return The tibble of [resid_cor()]; without the columns `se` and `z` if `se = FALSE`.
#' @keywords internal
#' @noRd
.resid_cor_table <- function(fit, type, se = TRUE) {
  .resid_assert_unconditional(fit)
  x <- lavaan::lavResiduals(fit, type = type, se = se, zstat = se, summary = FALSE)

  tidy_one <- function(lst) {
    have_se <- !is.null(lst$cov.se)
    have_z  <- !is.null(lst$cov.z)

    cov_tbl <- tibble::as_tibble(as.matrix(lst$cov), .name_repair = "minimal") |>
      dplyr::mutate(v1 = colnames(lst$cov))

    long <- tidyr::pivot_longer(
      cov_tbl,
      cols = -tidyselect::all_of("v1"),
      names_to = "v2",
      values_to = "cor"
    ) |>
      dplyr::mutate(
        v1c  = pmin(.data$v1, .data$v2),
        v2c  = pmax(.data$v1, .data$v2),
        pair = paste0(.data$v1c, "-", .data$v2c)
      ) |>
      dplyr::filter(.data$v1 != .data$v2) |>
      dplyr::distinct(.data$pair, .keep_all = TRUE) |>
      dplyr::transmute(
        v1   = .data$v1c,
        v2   = .data$v2c,
        pair = .data$pair,
        cor  = .data$cor
      )

    if (have_se) {
      se_tbl <- tibble::as_tibble(as.matrix(lst$cov.se), .name_repair = "minimal") |>
        dplyr::mutate(v1 = colnames(lst$cov.se)) |>
        tidyr::pivot_longer(
          cols = -tidyselect::all_of("v1"),
          names_to = "v2",
          values_to = "se"
        ) |>
        dplyr::mutate(
          v1 = pmin(.data$v1, .data$v2),
          v2 = pmax(.data$v1, .data$v2),
          pair = paste0(.data$v1, "-", .data$v2)
        ) |>
        dplyr::distinct(.data$pair, .keep_all = TRUE) |>
        dplyr::select("pair", "se")
      long <- dplyr::left_join(long, se_tbl, by = "pair")
    }

    if (have_z) {
      z_tbl <- tibble::as_tibble(as.matrix(lst$cov.z), .name_repair = "minimal") |>
        dplyr::mutate(v1 = colnames(lst$cov.z)) |>
        tidyr::pivot_longer(
          cols = -tidyselect::all_of("v1"),
          names_to = "v2",
          values_to = "z"
        ) |>
        dplyr::mutate(
          v1 = pmin(.data$v1, .data$v2),
          v2 = pmax(.data$v1, .data$v2),
          pair = paste0(.data$v1, "-", .data$v2)
        ) |>
        dplyr::distinct(.data$pair, .keep_all = TRUE) |>
        dplyr::select("pair", "z")
      long <- dplyr::left_join(long, z_tbl, by = "pair")
    }

    long |>
      dplyr::mutate(
        dplyr::across(dplyr::any_of(c("cor", "se", "z")), ~ as.double(.)),
        abs_cor = as.double(abs(.data$cor))
      ) |>
      dplyr::relocate("abs_cor", .after = "cor")
  }

  ng <- lavaan::lavInspect(fit, "ngroups")
  if (identical(ng, 1L)) {
    tidy_one(x) |>
      dplyr::arrange(dplyr::desc(.data$abs_cor))
  } else {
    labs <- tryCatch(lavaan::lavInspect(fit, "group.label"), error = function(e) NULL)
    if (is.null(labs) || length(labs) != ng) labs <- as.character(seq_len(ng))

    out <- lapply(seq_len(ng), function(g) {
      tg <- tidy_one(x[[g]])
      tg$group <- labs[g]
      tg
    }) |>
      dplyr::bind_rows()

    out |>
      dplyr::arrange(.data$group, dplyr::desc(.data$abs_cor))
  }
}

#' Error for models fitted with `conditional.x = TRUE`
#'
#' For these models `lavaan::lavResiduals()` returns no element `cov`. It has the residuals of
#' the items given the covariates (`res.cov`) and those of the slopes of the items on the
#' covariates (`res.slopes`) instead. Whether and how lavDiag should show them is an open
#' question (`dev/decisions.md`, entry 63 and "Open questions").
#'
#' lavaan sets the option to `FALSE` for models without exogenous covariates.
#' @param fit A fitted `lavaan` object.
#' @return Invisibly `TRUE`; an error for models with `conditional.x = TRUE`.
#' @keywords internal
#' @noRd
.resid_assert_unconditional <- function(fit) {
  if (!isTRUE(lavaan::lavInspect(fit, "options")$conditional.x)) return(invisible(TRUE))
  covariates <- paste(unique(unlist(lavaan::lavNames(fit, "ov.x"))), collapse = ", ")
  # No call: the user called resid_cor(), hopper_plot(), resid_qq() or resid_corrplot()
  rlang::abort(c(
    paste0("Residual correlations are not available for models fitted with `conditional.x = TRUE`, ",
           "which analyse the items given the covariates (", covariates, ")."),
    i = "This is the default of lavaan for models with ordinal items and exogenous covariates.",
    i = paste0("Refit the model with `conditional.x = FALSE`. See \"Models with covariates\" in ",
               "`?resid_cor`.")
  ), call = NULL)
}
