# Centred nonparametric bootstrap reference.
#
# For each draw the N rows of the observed data are resampled with replacement
# (N out of N) and the model is refitted, starting from the observed-data
# estimates:
#   continuous cells: ML refit on the sample covariance matrix of the resample
#   ordinal cells:    refit of the resampled data frame with the observed-data
#                     options (DWLS, polychorics); a resample in which an item
#                     lost a category is returned as NA by refit_resid() and
#                     kept as a failed draw
# The null draw is the CENTRED residual vector r_star - r_obs. Under the
# bootstrap centring principle for tests (Hall & Wilson, 1991, Biometrics 47,
# 757-762), the distribution of r_star - r_obs estimates the sampling
# distribution of r_obs around its population value, which is zero when the
# model is true. Centring is done on the signed vector; absolute values and
# ordering are applied later by evaluate_reference().
#
# No set.seed() and no parallelism here: the runner seeds each replicate and
# parallelises over replicates.

# Uncentred bootstrap residual vectors (B rows x P_PAIRS); used by
# reference_fun() and by check_bootstrap.R.
bootstrap_resid_raw <- function(obs, B = B_REF) {
  N <- obs$N
  out <- matrix(NA_real_, B, P_PAIRS)
  if (obs$cell$type == "ordinal") {
    dat <- obs$data
    for (b in seq_len(B)) {
      idx <- sample.int(N, N, replace = TRUE)
      d_b <- dat[idx, , drop = FALSE]
      rownames(d_b) <- NULL
      out[b, ] <- refit_resid(obs, data = d_b)
    }
  } else {
    X <- as.matrix(obs$data)
    for (b in seq_len(B)) {
      idx <- sample.int(N, N, replace = TRUE)
      out[b, ] <- refit_resid(obs, S = stats::cov(X[idx, , drop = FALSE]))
    }
  }
  out
}

reference_fun <- function(obs) {
  r_star <- bootstrap_resid_raw(obs, B_REF)
  sweep(r_star, 2L, obs$r)   # r_star - r_obs, row-wise; NA rows stay NA
}
