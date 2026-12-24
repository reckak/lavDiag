# The documented values of `type` of resid_cor() and resid_corrplot()
resid_types <- c("cor.bentler", "cor.bollen", "cor", "raw")

# The three-factor model with one residual variance for all items. It does not reproduce
# the observed variances, so the three types of residuals differ (they are equal to about
# 1e-7 for the model with free variances).
model_hs_equal_var <- paste0(
  .model_hs_ord, paste(sprintf("\n  x%d ~~ v*x%d", 1:9, 1:9), collapse = "")
)

# Arguments of the calls of lavaan::lavResiduals() that `expr` makes, one list per call. An
# argument that is not in the list has lavaan's default: `zstat` and `summary` TRUE, `se`
# FALSE.
residual_calls <- function(expr) {
  original <- lavaan::lavResiduals
  calls <- list()
  local_mocked_bindings(
    lavResiduals = function(object, ...) {
      calls[[length(calls) + 1L]] <<- list(...)
      original(object, ...)
    },
    .package = "lavaan"
  )
  force(expr)
  calls
}
