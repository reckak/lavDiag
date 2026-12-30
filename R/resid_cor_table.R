#' Tidy table of the residuals of lavaan
#'
#' `summary = FALSE`: for its summary statistics, `lavaan::lavResiduals()` computes the
#' covariance matrix of all residuals once more, and nothing here reads them.
#' @param fit A fitted `lavaan` object.
#' @param type See [resid_cor()].
#' @param se `FALSE` for the residuals alone, without standard errors and z-statistics.
#'   This needs no covariance matrix of the residuals, the slow part.
#' @return The tibble of [resid_cor()] without the p-values; without the columns `se` and `z` if
#'   `se = FALSE`.
#' @keywords internal
#' @noRd
.resid_cor_table <- function(fit, type, se = TRUE) {
  x <- lavaan::lavResiduals(fit, type = type, se = se, zstat = se, summary = FALSE)
  conditional <- .resid_conditional(fit)

  tidy_one <- function(lst) {
    if (conditional) {
      slopes <- .resid_slope_rows(lst)
      lst    <- list(cov = lst$res.cov, cov.se = lst$res.cov.se, cov.z = lst$res.cov.z)
    }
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

    # lavaan's classes of matrices cannot be combined with the numbers of the slopes
    long <- dplyr::mutate(long, dplyr::across(dplyr::any_of(c("cor", "se", "z")), ~ as.double(.)))
    if (conditional) {
      long <- dplyr::mutate(long, kind = if (type == "raw") "covariance" else "correlation",
                            .after = "pair") |>
        dplyr::bind_rows(slopes)
    }

    long |>
      dplyr::mutate(abs_cor = abs(.data$cor)) |>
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

#' Was the model fitted with `conditional.x = TRUE`?
#'
#' For these models `lavaan::lavResiduals()` returns no element `cov`. It has the residuals of
#' the other variables given the covariates (`res.cov`) and those of their slopes on the covariates
#' (`res.slopes`) instead. lavaan sets the option to `FALSE` for models without exogenous
#' covariates.
#' @param fit A fitted `lavaan` object.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
.resid_conditional <- function(fit) isTRUE(lavaan::lavInspect(fit, "options")$conditional.x)

#' Rows of the table of residuals for the slopes on the covariates
#' @param lst Result of `lavaan::lavResiduals()` for one group of a model with
#'   `conditional.x = TRUE`.
#' @return Tibble with one row per variable and covariate and the columns `v1`, `v2`, `pair`, `kind`,
#'   `cor` and, if lavaan returned them, `se` and `z`. The names in a pair are in alphabetical
#'   order, as in the other rows.
#' @keywords internal
#' @noRd
.resid_slope_rows <- function(lst) {
  slopes <- lst$res.slopes
  y  <- rownames(slopes)[row(slopes)]
  x  <- colnames(slopes)[col(slopes)]
  v1 <- pmin(y, x)
  v2 <- pmax(y, x)
  out <- tibble::tibble(v1 = v1, v2 = v2, pair = paste0(v1, "-", v2), kind = "slope",
                        cor = as.vector(slopes))
  if (!is.null(lst$res.cov.se)) out$se <- as.vector(lst$res.slopes.se)
  if (!is.null(lst$res.cov.z))  out$z  <- as.vector(lst$res.slopes.z)
  out
}

#' Sentence below the plots of residuals for models with `conditional.x = TRUE`
#' @param fit A fitted `lavaan` object.
#' @param slopes Does the plot show the slopes on the covariates?
#' @return Single string, or `NULL` for other models.
#' @keywords internal
#' @noRd
.resid_conditional_caption <- function(fit, slopes = TRUE) {
  if (!.resid_conditional(fit)) return(NULL)
  x <- unique(unlist(lavaan::lavNames(fit, "ov.x")))
  x <- if (length(x) > 3L) paste(length(x), "covariates") else paste(x, collapse = ", ")
  paste0("Residuals given ", x, if (slopes) "; pairs with a covariate: standardized slopes")
}
