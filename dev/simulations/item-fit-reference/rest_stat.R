# The item against the other items: predictive residuals for the pilot in pilot_rest.R (README.md,
# "Pilot: the item against the other items"). Source common.R first.
#
# With the parameters of a model fitted to ALL items, for item j and case i
#   m = E[y_ij | y_i,-j],   v = Var(y_ij | y_i,-j),   r = y_ij - m,
# where y_i,-j are the responses of the case to all other items of the model, those of other factors
# too. The cases are ordered by m, and r is summarized by the statistics of binned_stat.R with
# var = v. Unlike a score, m never uses the response that it is compared with.
#
# Continuous items: y ~ N(mu, S), mu = nu + Lambda alpha, S = Lambda Phi Lambda' + Theta. With
# P = S^-1, the conditional normal distribution of y_j given the rest has
#   v = 1 / P_jj,   y_j - m = [P (y - mu)]_j / P_jj.
# Ordinal items (scores 1..K):
#   P(y_j = c | y_-j) = integral of P(y_j = c | eta) p(eta | y_-j) d eta,
#   p(eta | y_-j) proportional to phi(eta; alpha, Phi) prod_{k != j} P(y_k | eta),
#   P(y_k <= c | eta) = pnorm((tau_kc - nu_k - lambda_k' eta) / sqrt(theta_kk)),
# as a sum over a grid of equally spaced nodes for z, eta = alpha + chol(Phi)' z, z ~ N(0, I).
# Residual covariances are not supported (the models of the study have none).

# Nodes per latent variable and largest |z|, by the number of latent variables (check_rest.R,
# section 4)
REST_NODES <- list(one = c(nodes = 121, limit = 6), more = c(nodes = 21, limit = 5))

rest_grid <- function(par, nodes = NULL, limit = NULL) {
  q <- length(par$lv)
  d <- REST_NODES[[if (q == 1L) "one" else "more"]]
  if (is.null(nodes)) nodes <- d[["nodes"]]
  if (is.null(limit)) limit <- d[["limit"]]
  z <- as.matrix(expand.grid(rep(list(seq(-limit, limit, length.out = nodes)), q)))
  list(eta = z %*% chol(par$phi) + rep(par$alpha, each = nrow(z)), logw = -rowSums(z^2) / 2)
}

#' @param par fi_params() of a fit with one group.
#' @param y N x J matrix of the data; ordinal items as codes 1..K.
#' @param ... `nodes`, `limit` for rest_grid().
#' @return list(m, v): N x J matrices.
rest_moments <- function(par, y, ...) {
  if (!is.null(par$groups)) stop("One group only.", call. = FALSE)
  if (any(par$theta[row(par$theta) != col(par$theta)] != 0)) stop("Residual covariances.", call. = FALSE)
  N <- nrow(y)
  J <- ncol(y)
  if (is.null(par$tau)) {
    P <- solve(par$lambda %*% par$phi %*% t(par$lambda) + par$theta)
    r <- (y - rep(par$nu + drop(par$lambda %*% par$alpha), each = N)) %*% P / rep(diag(P), each = N)
    return(list(m = unname(y - r), v = matrix(1 / diag(P), N, J, byrow = TRUE)))
  }
  grid <- rest_grid(par, ...)
  # Per item: categories x nodes, probabilities and their logarithms (never -Inf, so that they can
  # be subtracted below)
  prob <- lapply(seq_len(J), function(j) {
    x   <- par$nu[j] + drop(grid$eta %*% par$lambda[j, ])
    cum <- vapply(par$tau[[j]], function(tau) stats::pnorm((tau - x) / sqrt(par$theta[j, j])), x)
    t(cbind(cum, 1) - cbind(0, cum))
  })
  logp <- lapply(prob, function(p) log(pmax(p, 1e-300)))
  m <- v <- matrix(NA_real_, N, J)
  # Log-likelihood of every distinct pattern of all items at every node
  key  <- function(y) do.call(paste, as.data.frame(y))
  full <- key(y)
  pat  <- y[!duplicated(full), , drop = FALSE]
  ll   <- matrix(0, nrow(pat), nrow(grid$eta))
  for (k in seq_len(J)) ll <- ll + logp[[k]][pat[, k], , drop = FALSE]
  ll <- ll + rep(grid$logw, each = nrow(pat))
  for (j in seq_len(J)) {
    # One calculation per pattern of the other items: such cases must have exactly equal m, because
    # equal values share a bin
    rest <- key(pat[, -j, drop = FALSE])
    one  <- which(!duplicated(rest))
    l    <- ll[one, , drop = FALSE] - logp[[j]][pat[one, j], , drop = FALSE]
    post <- exp(l - apply(l, 1L, max))
    pc   <- tcrossprod(post, prob[[j]]) / rowSums(post)              # patterns x categories
    sc   <- seq_len(ncol(pc))
    m1   <- drop(pc %*% sc)
    v1   <- rowSums(pc * (rep(sc, each = nrow(pc)) - m1)^2)          # never negative
    i    <- match(key(y[, -j, drop = FALSE]), rest[one])
    m[, j] <- m1[i]
    v[, j] <- v1[i]
  }
  list(m = m, v = v)
}

# J x 16 (fi_stat_variants()) statistics of one dataset
rest_stats <- function(par, y, ...) {
  x <- rest_moments(par, y, ...)
  t(vapply(seq_len(ncol(y)), function(j) {
    fi_bin_stats(y[, j, drop = FALSE] - x$m[, j], x$v[, j, drop = FALSE], fi_order(x$m[, j, drop = FALSE]))[1L, ]
  }, numeric(nrow(fi_stat_variants()))))
}
