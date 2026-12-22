# Oracle reference (harness check, not a candidate): null draws are residuals of
# the model refitted to fresh datasets from the TRUE null population of the
# cell's data type. Under a true model the observed and reference curves are
# exchangeable, so every test must reject at exactly its nominal rate.

reference_fun <- function(obs) {
  cell <- obs$cell
  cell$misspec <- FALSE
  ch <- chol(pop_sigma(FALSE))
  tau <- pop_thresholds()
  out <- matrix(NA_real_, B_REF, P_PAIRS)
  for (b in seq_len(B_REF)) {
    Z <- matrix(stats::rnorm(cell$N * 9), cell$N, 9) %*% ch
    if (cell$type == "nonnormal") Z <- Z * sqrt(ifelse(stats::runif(cell$N) < 0.1, 9, 1) / 1.8)
    if (cell$type == "ordinal") {
      dat <- as.data.frame(Z)
      names(dat) <- VN
      for (j in seq_along(VN)) dat[[j]] <- findInterval(dat[[j]], tau[[j]]) + 1L
      out[b, ] <- refit_resid(obs, data = dat)
    } else {
      out[b, ] <- refit_resid(obs, S = stats::cov(Z))
    }
  }
  out
}
