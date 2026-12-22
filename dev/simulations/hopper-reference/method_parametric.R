# Parametric simulation reference: the model fitted to the observed data is
# treated as the true model. Null datasets are generated from it and the model
# is refitted to each (starting from the observed-data estimates, via
# refit_resid()); the draw is the refitted residual-correlation vector, as is.
#
#   continuous cells ("normal" and "nonnormal"): the sample covariance matrix
#     of N multivariate normal rows with the model-implied covariance Sigma is
#     drawn directly as W / (N - 1), W ~ Wishart(N - 1, Sigma), which has the
#     same distribution (stats::rWishart). NORMAL data are generated also in the
#     "nonnormal" cells: this is the weakness of the method that the study
#     quantifies, deliberately not corrected.
#   ordinal cells: multivariate normal latent responses with the model-implied
#     latent correlation matrix are cut at the estimated thresholds into
#     integer categories 1..N_CAT.
#
# If the implied matrix is not positive definite the whole reference is NA.
# No set.seed() here (the runner seeds each replicate) and no parallelism.

# Model-implied covariance (continuous) or latent correlation matrix (ordinal,
# delta parameterization: unit diagonal), rows/columns in VN order.
parametric_sigma <- function(fit) {
  Sg <- fit@implied$cov[[1]]
  dimnames(Sg) <- list(lavaan::lavNames(fit, "ov"), lavaan::lavNames(fit, "ov"))
  Sg[VN, VN]
}

# Estimated thresholds as a list in VN order, each sorted increasingly as
# lavaan stores them ("y1|t1", "y1|t2", ...).
parametric_thresholds <- function(fit) {
  th <- lavaan::lavInspect(fit, "th")
  item <- sub("\\|t[0-9]+$", "", names(th))
  step <- as.integer(sub("^.*\\|t", "", names(th)))
  lapply(VN, function(v) {
    i <- which(item == v)
    unname(th[i][order(step[i])])
  })
}

# Generate one ordinal dataset of size N from a Cholesky factor `ch` of the
# latent correlation matrix and the thresholds `tau`.
parametric_ordinal_data <- function(N, ch, tau) {
  Z <- matrix(stats::rnorm(N * length(VN)), N, length(VN)) %*% ch
  dat <- as.data.frame(Z)
  names(dat) <- VN
  for (j in seq_along(VN)) dat[[j]] <- findInterval(dat[[j]], tau[[j]]) + 1L
  dat
}

reference_fun <- function(obs) {
  out <- matrix(NA_real_, B_REF, P_PAIRS)
  Sg <- parametric_sigma(obs$fit)
  ch <- tryCatch(chol(Sg), error = function(e) NULL)
  if (is.null(ch)) return(out)  # implied matrix not positive definite
  N <- obs$N
  if (obs$cell$type == "ordinal") {
    tau <- parametric_thresholds(obs$fit)
    for (b in seq_len(B_REF)) {
      out[b, ] <- refit_resid(obs, data = parametric_ordinal_data(N, ch, tau))
    }
  } else {
    W <- stats::rWishart(B_REF, df = N - 1, Sigma = Sg)
    for (b in seq_len(B_REF)) {
      out[b, ] <- refit_resid(obs, S = W[, , b] / (N - 1))
    }
  }
  out
}
