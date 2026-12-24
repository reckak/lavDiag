#' Check the argument `type` of [resid_cor()] and [resid_corrplot()]
#'
#' The values are the types of `lavaan::lavResiduals()` that are residual correlations or
#' covariances. `lav_residuals()`, which `lavResiduals()` calls, checks `type` against the
#' same list in every version of lavaan on CRAN that has `lavResiduals()` (0.6-3 to 0.7-4;
#' read in `R/lav_residuals.R` of each release): `"raw"`, `"cor"`, `"cor.bollen"`,
#' `"cor.bentler"`, their other names `"cor.eqs"`, `"rmr"`, `"srmr"` and `"crmr"`, and
#' `"normalized"`, `"standardized"` and `"standardized.mplus"`, which are not on the scale
#' of a correlation or covariance.
#'
#' `"cor.sample"`, `"cov"` and `"cov.sample"` were values of `type` in lavDiag up to 0.2.0.
#' They are in none of these versions of lavaan, so every call with them ended in lavaan's
#' error `unknown argument for type`. Here they get an error that says so, and for `"cov"`
#' names `"raw"`.
#'
#' A string that is the beginning of exactly one value is completed, as by `match.arg()`.
#' @param type The argument of the caller: one string, or the vector of all values, which
#'   is its default.
#' @param call Environment of the function to name in the error.
#' @return One of `"cor.bentler"`, `"cor.bollen"`, `"cor"` and `"raw"`.
#' @keywords internal
#' @noRd
.resid_type <- function(type, call = rlang::caller_env()) {
  choices <- c("cor.bentler", "cor.bollen", "cor", "raw")
  if (identical(type, choices)) return(choices[[1L]])

  one_of <- "`type` must be one of \"cor.bentler\", \"cor.bollen\", \"cor\" or \"raw\""
  if (!is.character(type) || length(type) != 1L || is.na(type)) {
    rlang::abort(paste0(one_of, "."), call = call)
  }
  if (type %in% c("cor.sample", "cov", "cov.sample")) {
    rlang::abort(c(
      paste0(
        "`type = \"", type, "\"` is no longer a value of `type`: ",
        "`lavaan::lavResiduals()` does not accept it, so it never worked."
      ),
      if (identical(type, "cov")) c(i = "Use `type = \"raw\"` for residual covariances."),
      i = paste0(one_of, ".")
    ), call = call)
  }
  i <- pmatch(type, choices)
  if (is.na(i)) rlang::abort(paste0(one_of, ", not \"", type, "\"."), call = call)
  choices[[i]]
}
