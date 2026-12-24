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
