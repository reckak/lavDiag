# Internal helpers of person_fit(): the distance of every person from the model.
#
# Model of a group (`.pv_group_params()`, see plausible_values_helpers.R):
#   y* = nu + Lambda eta + eps,  eta ~ N(alpha, Phi),  eps ~ N(0, Theta);
# a continuous item is observed as y = y*, an ordinal item has the category c if
# tau_(c-1) < y* <= tau_c. L are the columns of Lambda with a loading other than 0 (a
# second-order factor has none) and mu = nu + Lambda alpha (`center` in the code).
#
# The distance is the squared Mahalanobis distance of the residuals of Bartlett's factor scores,
#   (y* - mu)' M (y* - mu),  M = Theta^-1 - Theta^-1 L (L' Theta^-1 L)^-1 L' Theta^-1,
# as in lavaan::lavPredict(type = "resid", method = "ML", mdist = TRUE) (see the tests for
# the cases in which lavaan 0.7-4 deviates from this formula). M L = 0, so it does not
# depend on the factor values: it equals eps' M eps, which has the expected value
# df = p - rank(L). M = B B' with a p x df matrix B (`.person_fit_root()`).
#
# * Continuous indicators only: d2 = |B' (y - mu)|^2 over the items that the person answered,
#   with L, Theta and df of these items (`.person_fit_closed()`).
# * With ordinal indicators y* is not observed, and d2 = E(eps' M eps | answers) over all items;
#   missing answers are averaged out, so that df is the same for everybody.
#
# The expected value is an integral over the variables that make the items independent. With
# Theta = D + A A', D diagonal (`.person_fit_split_errors()`), these are z = (eta - alpha, xi):
#   y*_j - mu_j = t_j + e_j,  t = W z,  W = [L, A],  e_j ~ N(0, D_jj),
#   z ~ N(0, P),  P = blockdiag(Phi, I).
# Given z, an item contributes three functions of t_j: l, the log-likelihood of the answer, and
# m and v, mean and variance of e_j given the answer. With g = A xi + m,
#   E(eps' M eps | z, answers) = g' M g + sum_j M_jj v_j.
# Its mean over p(z | answers) is computed by importance sampling with a few nodes that are placed
# at the mode of every person and scaled by the curvature there (`.person_fit_chunk()`).

# Newton steps to the mode. The number is fixed: a stopping rule would make the values of a
# person depend on the other persons of the chunk.
.person_fit_newton <- 6L
# SD of the nodes relative to the normal approximation at the mode. Chosen by trial: of 1, 1.05,
# 1.1 and 1.2, this one is the best compromise over the models tried, although 1 or 1.1 is better
# for some of them (dev/simulations/person-fit-function/distance_checks.log, section 2).
.person_fit_widen  <- 1.05
# Persons x nodes x items of one chunk, which sets its memory: three matrices of this size exist at
# the same time (24 MB). The speed is about the same from 3e5 to 4e6.
.person_fit_cells  <- 1e6
# Tables of the ordinal items: distance of the entries and largest range on either side, both in
# units of sqrt(D_jj). The second one matters only for errors with a variance near 0, for which a
# table over the whole range would not fit into memory.
.person_fit_step   <- 0.01
.person_fit_reach  <- 100

# Model -----------------------------------------------------------------------------

#' Everything that the distances of a group need and that does not depend on the answers
#'
#' @param par Parameters of the group (`.pv_group_params()`).
#' @return List with `L`, `Theta`, `center` (mu), `df` (all items answered), `ordinal` (is any
#'   item ordinal?), and `Phi` and `S` for `.person_fit_extreme()`: the covariance matrix of the factors in
#'   `L`, and that of the items with the larger variances of the ordinal ones (person_fit_extreme.R). With
#'   ordinal items also `k` (number of factors in `L`), `B`, `A`, `W`, `P_inv`, `nodes`
#'   (`.person_fit_nodes()`) and `items` (`.person_fit_item()`, one per item).
#' @noRd
#' @keywords internal
.person_fit_model <- function(par) {
  used   <- colSums(par$L != 0) > 0
  L      <- par$L[, used, drop = FALSE]
  center <- par$nu + drop(par$L %*% par$alpha)
  B      <- .person_fit_root(L, par$Theta)
  Phi    <- par$Phi[used, used, drop = FALSE]
  S      <- unname(L %*% tcrossprod(Phi, L) + par$Theta)
  for (j in which(par$ord)) S[j, j] <- S[j, j] / .person_fit_kept((par$tau[[j]] - center[j]) / sqrt(S[j, j]))
  mod    <- list(L = L, Theta = par$Theta, center = unname(center), df = ncol(B),
                 ordinal = any(par$ord), Phi = Phi, S = S)
  if (!mod$ordinal) return(mod)

  err <- .person_fit_split_errors(par$Theta)
  k   <- ncol(L)
  W   <- unname(cbind(L, err$A))
  P   <- diag(ncol(W))
  P[seq_len(k), seq_len(k)] <- par$Phi[used, used]
  sd_t  <- sqrt(rowSums((W %*% P) * W))
  items <- lapply(seq_along(center), function(j) {
    cuts <- if (par$ord[j]) par$tau[[j]] - center[j]
    .person_fit_item(cuts, D = err$D[j], range = 8 * sd_t[j])
  })
  c(mod, list(k = k, B = B, A = err$A, W = W, P_inv = chol2inv(chol(P)),
              nodes = .person_fit_nodes(ncol(W)), items = items))
}

#' Root B of the matrix M = B B' of the distance
#'
#' With Theta = U'U, M = U^-1 (I - Q Q') U'^-1, where Q is an orthonormal basis of the columns of
#' U'^-1 L; B = U^-1 Q2 with the basis Q2 of the orthogonal complement. Unlike the formula with
#' (L' Theta^-1 L)^-1, this also holds if L does not have full column rank, e.g. if nobody
#' answered the items of a factor.
#' @return Matrix with a row for every item and p - rank(L) columns, the degrees of freedom.
#' @noRd
#' @keywords internal
.person_fit_root <- function(L, Theta) {
  U    <- chol(unname(Theta))
  qr_L <- qr(backsolve(U, unname(L), transpose = TRUE))
  Q2   <- qr.Q(qr_L, complete = TRUE)[, seq_len(nrow(L)) > qr_L$rank, drop = FALSE]
  if (ncol(Q2)) backsolve(U, Q2) else Q2
}

#' Independent errors and further factors: Theta = D + A A'
#'
#' For every block of items that are connected by correlated errors, with the eigenvalues lambda
#' and eigenvectors V of their correlation matrix: D_jj = min(lambda) theta_jj and
#' A = diag(theta)^(1/2) V diag(lambda - min(lambda))^(1/2). This leaves as much variance as
#' possible in D and needs no factor for the smallest eigenvalue, i.e. one for a pair of items.
#' @return `list(D, A)`: the diagonal of D, and A with 0 columns if no errors are correlated.
#' @noRd
#' @keywords internal
.person_fit_split_errors <- function(Theta) {
  Theta <- unname(Theta)
  D     <- diag(Theta)
  # items that can be reached from each other over correlated errors
  linked <- Theta != 0
  while (any((linked %*% linked > 0) != linked)) linked <- linked %*% linked > 0
  blocks <- split(seq_along(D), max.col(linked, "first"))

  parts <- lapply(unname(blocks[lengths(blocks) > 1L]), function(b) {
    e    <- eigen(stats::cov2cor(Theta[b, b]), symmetric = TRUE)
    more <- e$values - min(e$values)
    keep <- more > 1e-10
    a    <- matrix(0, length(D), sum(keep))
    a[b, ] <- sqrt(D[b]) * e$vectors[, keep] * rep(sqrt(more[keep]), each = length(b))
    list(a = a, b = b, D = min(e$values) * D[b])
  })
  for (part in parts) D[part$b] <- part$D
  list(D = D, A = do.call(cbind, c(list(matrix(0, length(D), 0L)), lapply(parts, `[[`, "a"))))
}

#' Nodes of the integration, the same for all persons
#'
#' One dimension: evenly spaced points. More dimensions: the quasi-random R_d sequence
#' u_rk = frac(0.5 + r / g^k), with g the positive root of g^(K + 1) = g + 1, as normal quantiles,
#' transformed linearly to mean 0 and covariance matrix I, which makes the integral exact for
#' linear and nearly exact for quadratic functions of z if the posterior is normal.
#' @param K Number of dimensions.
#' @param R Number of nodes.
#' @return `list(z, log_q)`: matrix with a row for every node, and the log density of the
#'   distribution that the nodes represent, up to a constant.
#' @noRd
#' @keywords internal
.person_fit_nodes <- function(K, R = max(32L, 4L * K)) {
  if (K == 1L) return(list(z = matrix(seq(-5, 5, length.out = R)), log_q = numeric(R)))
  g <- 2
  for (i in seq_len(60L)) g <- (1 + g)^(1 / (K + 1))          # a contraction, converges to the root
  u <- 0.5 + outer(seq_len(R), g^-seq_len(K))
  z <- stats::qnorm(u - floor(u))
  z <- z - rep(colMeans(z), each = R)
  z <- t(backsolve(chol(crossprod(z) / R), t(z), transpose = TRUE))
  list(z = z, log_q = -rowSums(z^2) / 2)
}

# Items given the linear predictor ----------------------------------------------------

#' Log-likelihood of a category, and mean and variance of the error in it
#'
#' For lower < t + e <= upper, e ~ N(0, D): log P, E(e | category) and Var(e | category).
#' Everything is computed on the log scale and in the tail in which both limits are small, so
#' that the values keep their precision far away from the category, where P underflows.
#' `lower = -Inf, upper = Inf` gives 0, 0 and D, the values for a missing answer.
#' @param t,lower,upper Numeric vectors, recycled to a common length.
#' @return `list(l, m, v)`.
#' @noRd
#' @keywords internal
.person_fit_category <- function(t, lower, upper, D) {
  s    <- sqrt(D)
  lo   <- (lower - t) / s
  up   <- (upper - t) / s
  flip <- lo > 0
  log_b <- stats::pnorm(ifelse(flip, -lo, up), log.p = TRUE)
  log_a <- stats::pnorm(ifelse(flip, -up, lo), log.p = TRUE)
  l    <- log_b + log(-expm1(log_a - log_b))
  f_lo <- exp(stats::dnorm(lo, log = TRUE) - l)
  f_up <- exp(stats::dnorm(up, log = TRUE) - l)
  h    <- f_lo - f_up
  lo[is.infinite(lo)] <- 0                                    # x dnorm(x) is 0 at infinity
  up[is.infinite(up)] <- 0
  # v is a small difference of large numbers far away from the category; rounding must not take
  # it out of its limits
  v <- pmin(pmax(1 + lo * f_lo - up * f_up - h^2, 0), 1)
  list(l = l, m = s * h, v = D * v)
}

#' Description of an item for `.person_fit_answer()`
#'
#' The values of an ordinal item are kept in a table over t, because `pnorm()` for every person,
#' node and item would take most of the time. The table is only a cache for the usual range.
#' @param cuts Thresholds minus mu_j, `NULL` for a continuous item.
#' @param D Variance of the independent part of the error.
#' @param range Largest absolute value of t in the table.
#' @return List with `D`; for an ordinal item also `lower` and `upper`, the limits of the categories
#'   and, last, those for a missing answer, `n`, `to` and `per_unit` (number of entries, largest t
#'   and entries per unit of t) and `l`, `m`, `v` (n values for every category, one after another).
#' @noRd
#' @keywords internal
.person_fit_item <- function(cuts, D, range) {
  if (is.null(cuts)) return(list(D = D))
  lower <- c(-Inf, cuts, -Inf)
  upper <- c(cuts, Inf, Inf)
  step  <- .person_fit_step * sqrt(D)
  half  <- ceiling(min(range / step, .person_fit_reach / .person_fit_step))
  n     <- 2L * as.integer(half) + 1L
  t     <- rep(step * (-half):half, length(lower))
  c(list(D = D, lower = lower, upper = upper, n = n, to = half * step, per_unit = 1 / step),
    .person_fit_category(t, rep(lower, each = n), rep(upper, each = n), D))
}

#' The functions l, m and v of an item for the answers of persons
#'
#' @param t Linear predictors.
#' @param y Answers as prepared by `.person_fit_answers()`, of the length of `t`.
#' @param item `.person_fit_item()`.
#' @return `list(l, m, v)`.
#' @noRd
#' @keywords internal
.person_fit_answer <- function(t, y, item) {
  if (is.null(item$n)) {                                      # continuous
    missing <- is.na(y)
    m <- y - t
    m[missing] <- 0
    return(list(l = -m^2 / (2 * item$D), m = m, v = item$D * missing))
  }
  outside <- if (max(abs(t)) > item$to) which(abs(t) > item$to)
  at <- (t + item$to) * item$per_unit + 1.5                   # truncated: the nearest entry
  at[outside] <- 1
  at  <- as.integer(at + (y - 1) * item$n)
  out <- list(l = item$l[at], m = item$m[at], v = item$v[at])
  if (length(outside)) {
    k     <- y[outside]
    exact <- .person_fit_category(t[outside], item$lower[k], item$upper[k], item$D)
    for (f in names(out)) out[[f]][outside] <- exact[[f]]
  }
  out
}

# Distances -------------------------------------------------------------------------

#' Distance of every person of a group from the model
#'
#' @param y Data matrix of the group with the items in the order of the model: ordinal items as
#'   codes 1..K, `NA` for missing answers.
#' @param mod `.person_fit_model()`.
#' @param map Function with the interface of `lapply()` that runs the chunks, e.g. in parallel.
#' @return `list(d2, df, scores)` in the order of the rows of `y`. `scores` has the posterior means
#'   of eta - alpha for the factors with loadings; `NULL` with continuous indicators only. `d2` is
#'   `NA` where `df` is 0.
#' @noRd
#' @keywords internal
.person_fit_distance <- function(y, mod, map = lapply) {
  y <- unname(as.matrix(y))
  if (!mod$ordinal) return(.person_fit_closed(y, mod))

  y <- .person_fit_answers(y, mod)
  # Persons with the same answers get the same values to the last bit, which the comparison of
  # observed with simulated persons needs to count ties. It also saves time.
  id    <- vctrs::vec_group_id(y)
  y     <- y[!duplicated(id), , drop = FALSE]
  size  <- max(1L, as.integer(.person_fit_cells / (nrow(mod$nodes$z) * ncol(y))))
  rows  <- split(seq_len(nrow(y)), (seq_len(nrow(y)) - 1L) %/% size)
  chunks <- unname(lapply(rows, function(i) y[i, , drop = FALSE]))
  value <- do.call(rbind, map(chunks, .person_fit_chunk, mod = mod))[id, , drop = FALSE]

  scores <- value[, -1L, drop = FALSE]
  colnames(scores) <- colnames(mod$L)
  list(d2 = if (mod$df) value[, 1L] else rep(NA_real_, length(id)),
       df = rep(mod$df, length(id)), scores = scores)
}

#' Answers in the form that `.person_fit_answer()` needs
#' @param y Matrix without dimnames, see `.person_fit_distance()`.
#' @return `y` with continuous items as differences from mu, and missing answers to ordinal items as
#'   the category without limits.
#' @noRd
#' @keywords internal
.person_fit_answers <- function(y, mod) {
  for (j in seq_along(mod$items)) {
    item <- mod$items[[j]]
    if (is.null(item$n)) {
      y[, j] <- y[, j] - mod$center[j]
    } else {
      y[is.na(y[, j]), j] <- length(item$lower)
    }
  }
  y
}

#' Distances with continuous indicators only, one pattern of missing answers at a time
#' @noRd
#' @keywords internal
.person_fit_closed <- function(y, mod) {
  d2 <- rep(NA_real_, nrow(y))
  df <- integer(nrow(y))
  e  <- y - rep(mod$center, each = nrow(y))
  for (i in vctrs::vec_group_loc(is.na(y))$loc) {
    o <- !is.na(y[i[1L], ])
    if (!any(o)) next
    B <- .person_fit_root(mod$L[o, , drop = FALSE], mod$Theta[o, o, drop = FALSE])
    if (!ncol(B)) next
    d2[i] <- rowSums((e[i, o, drop = FALSE] %*% B)^2)
    df[i] <- ncol(B)
  }
  list(d2 = d2, df = df, scores = NULL)
}

#' Distances and scores of some persons with ordinal or mixed items
#'
#' Importance sampling with the nodes of `.person_fit_points()`.
#' @param y Answers as prepared by `.person_fit_answers()`.
#' @param mod `.person_fit_model()`.
#' @return Matrix with a row for every person: the distance, then the scores.
#' @noRd
#' @keywords internal
.person_fit_chunk <- function(y, mod) {
  n <- nrow(y)
  R <- nrow(mod$nodes$z)
  points <- .person_fit_points(y, mod)
  # Rows of x, t and g: all nodes of the first person, then those of the second one, ...
  x     <- points$x
  log_w <- points$log_w
  t <- tcrossprod(x, mod$W)
  g <- tcrossprod(x[, -seq_len(mod$k), drop = FALSE], mod$A)
  M_v   <- 0                                                  # sum_j M_jj v_j
  M_jj  <- rowSums(mod$B^2)
  for (j in seq_along(mod$items)) {
    f      <- .person_fit_answer(t[, j], rep(y[, j], each = R), mod$items[[j]])
    log_w  <- log_w + f$l
    g[, j] <- g[, j] + f$m
    M_v    <- M_v + M_jj[j] * f$v
  }

  w      <- .person_fit_weights(log_w, R)
  values <- cbind(rowSums((g %*% mod$B)^2) + M_v, x[, seq_len(mod$k)])
  vapply(seq_len(ncol(values)), function(k) colSums(matrix(w * values[, k], R)), numeric(n)) |>
    matrix(n)
}

#' Nodes of some persons, x_r = mode + widen U^-1 z_r
#'
#' H = U'U is the negative Hessian of the log posterior at the mode. The weight of a node is
#' p(answers | x_r) p(x_r) / q(z_r).
#' @inheritParams .person_fit_chunk
#' @return `list(x, log_w)`: matrix with a row for every node of the first person, then of the second
#'   one, ..., and log p(x_r) - log q(z_r), to which the log-likelihoods of the answers must be added.
#' @noRd
#' @keywords internal
.person_fit_points <- function(y, mod) {
  n <- nrow(y)
  z <- mod$nodes$z
  R <- nrow(z)
  K <- ncol(z)
  mode <- .person_fit_mode(y, mod)
  x <- vapply(seq_len(K), function(k) {
    shift <- tcrossprod(z[, k:K, drop = FALSE], matrix(mode$U_inv[, k, k:K], n))
    rep(mode$z[, k], each = R) + .person_fit_widen * as.vector(shift)
  }, numeric(n * R))
  dim(x) <- c(n * R, K)
  list(x = x, log_w = -rowSums((x %*% mod$P_inv) * x) / 2 - rep(mod$nodes$log_q, n))
}

#' Weights of the nodes from their logarithms
#' @param log_w Log weights, `R` nodes of every person one after another.
#' @return Vector like `log_w` with the sum 1 for every person.
#' @noRd
#' @keywords internal
.person_fit_weights <- function(log_w, R) {
  dim(log_w) <- c(R, length(log_w) / R)
  top <- log_w[cbind(max.col(t(log_w), "first"), seq_len(ncol(log_w)))]
  w   <- exp(log_w - rep(top, each = R))
  as.vector(w) / rep(colSums(w), each = R)
}

#' Mode of the posterior of z for every person, and the curvature there
#'
#' Newton steps from z = 0. For all kinds of answers dl/dt = m / D and d2l/dt2 = -(1 - v / D) / D,
#' so the gradient of the log posterior is W' (m / D) - P^-1 z and its negative Hessian
#' H = P^-1 + sum_j w_j w_j' (1 - v_j / D_jj) / D_jj, which is positive definite.
#' @inheritParams .person_fit_chunk
#' @return `list(z, U_inv)`: the modes (persons x K) and U^-1 of H = U'U (persons x K x K).
#' @noRd
#' @keywords internal
.person_fit_mode <- function(y, mod) {
  n  <- nrow(y)
  K  <- ncol(mod$W)
  D  <- vapply(mod$items, `[[`, 0, "D")
  # column (k, l) holds w_jk w_jl / D_jj, so that one product gives H for all persons
  k  <- rep(seq_len(K), K)
  l  <- rep(seq_len(K), each = K)
  WW <- mod$W[, k, drop = FALSE] * mod$W[, l, drop = FALSE] / D
  at <- function(z) {
    t <- tcrossprod(z, mod$W)
    m <- curv <- matrix(0, n, length(D))
    for (j in seq_along(D)) {
      f <- .person_fit_answer(t[, j], y[, j], mod$items[[j]])
      m[, j]    <- f$m
      curv[, j] <- 1 - f$v / D[j]
    }
    H <- array(curv %*% WW + rep(mod$P_inv, each = n), c(n, K, K))
    list(m = m, U_inv = .person_fit_inverse_root(H))
  }
  z <- matrix(0, n, K)
  for (step in seq_len(.person_fit_newton)) {
    now  <- at(z)
    grad <- now$m %*% (mod$W / D) - z %*% mod$P_inv
    # H^-1 grad = U^-1 (U'^-1 grad)
    half <- matrix(0, n, K)
    for (l in seq_len(K)) for (k in seq_len(l)) {
      half[, l] <- half[, l] + now$U_inv[, k, l] * grad[, k]
    }
    for (k in seq_len(K)) for (l in k:K) {
      z[, k] <- z[, k] + now$U_inv[, k, l] * half[, l]
    }
  }
  list(z = z, U_inv = at(z)$U_inv)
}

#' U^-1 of H = U'U (U upper triangular) for many small matrices at once
#' @param H Array n x K x K of positive definite matrices.
#' @return Array n x K x K.
#' @noRd
#' @keywords internal
.person_fit_inverse_root <- function(H) {
  K <- dim(H)[2L]
  U <- V <- array(0, dim(H))
  for (l in seq_len(K)) {
    for (k in seq_len(l)) {
      s <- H[, k, l]
      for (i in seq_len(k - 1L)) s <- s - U[, i, k] * U[, i, l]
      U[, k, l] <- if (k == l) sqrt(s) else s / U[, k, k]
    }
    V[, l, l] <- 1 / U[, l, l]
    for (k in seq_len(l - 1L)) {
      s <- 0
      for (i in k:(l - 1L)) s <- s + V[, k, i] * U[, i, l]
      V[, k, l] <- -s * V[, l, l]
    }
  }
  V
}
