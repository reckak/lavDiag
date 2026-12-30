# Mean residuals per bin, with their reference, for the study in README.md. Sourced into an
# environment inside the namespace of lavDiag. The method is that of item_fit(); this file was
# written before item_fit() kept its bins, and computes them itself.

# n, mean expected value, mean residual and its standard error per bin, item (in list elements) and
# draw of plausible values
band_bins <- function(data, par, scores, n_draws, n_bins) {
  out <- Map(function(y, p) {
    draws <- .pv_group_draws(y, p, n_draws = n_draws, burnin = .item_fit_burnin,
                             thin = .item_fit_thin, chain = length(scores) > 0L)
    eta <- matrix(aperm(draws, c(1L, 3L, 2L)), ncol = dim(draws)[2L])
    lapply(seq_len(ncol(y)), function(j) {
      sc    <- scores[[colnames(y)[j]]]
      seen  <- which(!is.na(y[, j]))
      n     <- length(seen)
      rows  <- rep((seq_len(n_draws) - 1L) * nrow(y), each = n) + seen
      m     <- .item_fit_moments(p, j, eta[rows, , drop = FALSE], sc)
      resid <- (if (p$ord[j]) sc[y[seen, j]] else y[seen, j]) - m$mean
      a <- array(NA_real_, c(n_bins, 4, n_draws),
                 list(NULL, c("n", "expected", "resid", "se"), NULL))
      for (d in seq_len(n_draws)) {
        i   <- (d - 1L) * n + seq_len(n)
        bin <- ceiling(n_bins * rank(m$mean[i], ties.method = "max") / n)
        s   <- rowsum(cbind(1, m$mean[i], resid[i], m$var[i]), bin)
        a[as.integer(rownames(s)), , d] <-
          cbind(s[, 1], s[, 2] / s[, 1], s[, 3] / s[, 1], sqrt(s[, 4]) / s[, 1])
      }
      a
    })
  }, data, par)
  unlist(unname(out), recursive = FALSE)
}
band_q1    <- function(a) mean(colSums((a[, "resid", ] / a[, "se", ])^2, na.rm = TRUE))
band_curve <- function(a, what = "resid") rowMeans(a[, what, , drop = FALSE], na.rm = TRUE)

# Per item: q, qs (Q1, observed and simulated), o, C (curves of mean residuals averaged over the
# draws; simulated datasets in the rows of C) and x (mean expected values)
band_curves <- function(fit, n_bins = 10L, n_draws = 5L) {
  info   <- model_info(fit)
  data   <- .item_fit_data(fit, info)
  par    <- .item_fit_params(fit, info, data)
  spec   <- .item_fit_refit_spec(fit, info)
  scores <- .ordinal_scores(fit, info)[info$ov_ordinal]
  obs    <- band_bins(data, par, scores, n_draws, n_bins)
  sims   <- lapply(seq_len(.item_fit_n_sim(length(obs))), function(r) {
    for (attempt in 1:100) {
      y   <- .item_fit_simulate(par, data)
      new <- .item_fit_try(y, par, spec, info)
      if (!is.null(new$par)) return(band_bins(y, new$par, scores, n_draws, n_bins))
    }
    stop("No usable dataset in 100 attempts.", call. = FALSE)
  })
  lapply(seq_along(obs), function(j) {
    s <- lapply(sims, `[[`, j)
    list(q = band_q1(obs[[j]]), qs = vapply(s, band_q1, 0), o = band_curve(obs[[j]]),
         x = band_curve(obs[[j]], "expected"), C = do.call(rbind, lapply(s, band_curve)))
  })
}
