# Internal helpers of person_fit(): how extreme the factor scores of every person are. This is the
# horizontal axis of the scatter plot of Yuan and Hayashi (2010, pp. 338-339), here with the scores that
# person_fit() has anyway. Notation as in person_fit_distance.R; o are the items that a person answered.
#
# Scores: the posterior means s = E(eta - alpha | answers). With continuous indicators only they are the
# regression scores s = Phi L_o' Sigma_oo^-1 (y_o - mu_o), otherwise those of `.person_fit_distance()`.
#
# Distance of the scores from the mean of the group:
#   f2 = s' V^- s,  V = Phi L_o' S_oo^-1 L_o Phi,
# where V is the covariance matrix of the scores of persons who answered the same items. With continuous
# indicators only, S = Sigma. An ordinal item counts as an indicator of lower reliability: its category
# keeps the share r_j of the variance of y*_j (`.person_fit_kept()`), and because
# E(eta | category) = b E(y*_j | category) with the slope b of the regression of eta on y*_j, the mean of the
# category is an indicator with this share of the reliability, so S_jj = Sigma_jj / r_j. V is then an
# approximation. The generalized inverse has the rank of L_o, so a factor without any answered item adds nothing.
#
# P-values (`.person_fit_test()`): chi-square with rank(L_o) degrees of freedom for continuous indicators,
# which is exact for normal data and known parameters. Otherwise the simulated persons. The covariance
# matrix of the scores of all simulated persons would not do: scores from fewer answers lie closer to the
# mean, so persons with complete answers would be extreme too often and the others hardly ever.

#' Share of the variance of a latent response that its category keeps
#'
#' Var(E(y* | category)) / Var(y*) = sum_c (dnorm(z_(c-1)) - dnorm(z_c))^2 / P_c.
#' @param z Standardized thresholds.
#' @return Single number. A category without probability adds nothing. At least 1e-8, because an item with
#'   practically one category would otherwise have no finite variance in S.
#' @noRd
#' @keywords internal
.person_fit_kept <- function(z) {
  z  <- c(-Inf, z, Inf)
  P  <- diff(stats::pnorm(z))
  h2 <- diff(stats::dnorm(z))^2
  max(sum(h2[P > 0] / P[P > 0]), 1e-8)
}

#' Scores of the persons of a group and their squared distance from the mean
#'
#' @param y Data matrix of the group as in `.person_fit_distance()`.
#' @param mod `.person_fit_model()`.
#' @param scores Posterior means of eta - alpha (`.person_fit_distance()`), `NULL` with continuous indicators
#'   only.
#' @return `list(scores, d2, df)` in the order of the rows of `y`: matrix with a column for every factor with
#'   loadings, f2, and the rank of the loadings of the answered items. `d2` is 0 if `df` is 0.
#' @noRd
#' @keywords internal
.person_fit_extreme <- function(y, mod, scores = NULL) {
  y      <- unname(as.matrix(y))
  closed <- is.null(scores)
  if (closed) {
    scores <- matrix(0, nrow(y), ncol(mod$L))
    e      <- y - rep(mod$center, each = nrow(y))
  }
  dimnames(scores) <- list(NULL, colnames(mod$L))
  LP <- unname(mod$L %*% mod$Phi)
  d2 <- numeric(nrow(y))
  df <- integer(nrow(y))
  for (i in vctrs::vec_group_loc(is.na(y))$loc) {
    o <- !is.na(y[i[1L], ])
    k <- .person_fit_rank(mod$L[o, , drop = FALSE])
    if (!k) next
    # S_oo = U'U and X = U'^-1 L_o Phi, so V = X'X: its eigenvectors are the right singular vectors of X, its
    # eigenvalues the squared singular values
    U <- chol(mod$S[o, o, drop = FALSE])
    X <- backsolve(U, LP[o, , drop = FALSE], transpose = TRUE)
    if (closed) scores[i, ] <- e[i, o, drop = FALSE] %*% backsolve(U, X)
    V     <- svd(X, nu = 0L)
    first <- seq_len(k)
    root  <- V$v[, first, drop = FALSE] * rep(1 / V$d[first], each = ncol(X))
    d2[i] <- rowSums((scores[i, , drop = FALSE] %*% root)^2)
    df[i] <- k
  }
  list(scores = scores, d2 = d2, df = df)
}

#' P-values of the distances of the scores
#'
#' @param extreme Result of `.person_fit_extreme()`: for all persons of the group with `reference = "chi-square"`,
#'   otherwise for the tested persons and then the simulated ones.
#' @param tested Row numbers of the tested persons in the data of the group.
#' @param n Number of persons in the data of the group.
#' @param reference See `.person_fit_test()`.
#' @return `list(scores, d2, df, p)` with one row or value for every person of the group, `NA` for persons who
#'   are not tested. With simulated persons, the values of chi-square are compared, not f2 itself, because
#'   the degrees of freedom differ between persons with other missing answers.
#' @noRd
#' @keywords internal
.person_fit_extreme_p <- function(extreme, tested, n, reference) {
  chisq <- function(log) stats::pchisq(extreme$d2, extreme$df, lower.tail = FALSE, log.p = log)
  if (reference == "chi-square") {
    from <- tested
    p    <- chisq(log = FALSE)[from]
  } else {
    from <- seq_along(tested)
    size <- -chisq(log = TRUE)
    p    <- .person_fit_p(size[from], size[-from])
  }
  out <- .person_fit_extreme_none(n, colnames(extreme$scores))
  out$scores[tested, ] <- extreme$scores[from, ]
  out$d2[tested] <- extreme$d2[from]
  out$df[tested] <- extreme$df[from]
  out$p[tested]  <- p
  out
}

#' Result of `.person_fit_extreme_p()` if nobody is tested
#' @param n Number of persons.
#' @param factors Names of the factors.
#' @noRd
#' @keywords internal
.person_fit_extreme_none <- function(n, factors) {
  list(scores = matrix(NA_real_, n, length(factors), dimnames = list(NULL, factors)),
       d2 = rep(NA_real_, n), df = rep(NA_integer_, n), p = rep(NA_real_, n))
}
