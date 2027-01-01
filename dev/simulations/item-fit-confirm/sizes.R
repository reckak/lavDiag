# Size of a misfit on one scale for all types of items, and the curves that have a given size. Writes sizes.csv.
#
#   Rscript dev/simulations/item-fit-confirm/sizes.R
#
# Sourced by check.R for its functions; the table is only written if the script is run. SIM_ROOT: directory of the
# table (default: the one of this file).
#
# An item has the latent response f(x) + e, x ~ N(0, 1), Var(e) = 1 - loading^2; an ordinal item cuts it at its
# thresholds. Size = root mean square distance over x between the expected score of the item and the closest curve of
# the fitted kind of model, divided by the SD of the item. The closest curve is the linear regression on x for a
# continuous item and the graded probit model with the highest expected log-likelihood for an ordinal one.
#
# sizes.csv, one row per curve:
#   part       earlier: last item (loading .8) of ../item-fit-statistics/; planned: curves for the wanted sizes
#   kind       quadratic, ceiling, wave; cubic (earlier, x^3 with a plus) or scurve (planned, x^3 with a minus)
#   type       names of ../item-fit-reference/: ord2, ord and ord5 have 2, 3 and 5 categories
#   shift      added to all thresholds of the type
#   size       the size (earlier) or the wanted size (planned)
#   amplitude  a in fq_curve(); empty if the kind cannot reach the size. The earlier quadratic curve has in addition a
#              loading that is smaller by sqrt(1 - share), so that the systematic variance stays the same

source(file.path("dev", "simulations", "item-fit-confirm", "quick.R"))

# Nodes for the factor, twice as fine as FS_X because a ceiling has a kink
FQ_X <- (-120:120) / 20
FQ_W <- stats::dnorm(FQ_X) / sum(stats::dnorm(FQ_X))

# Kinds of misfit: f(x, a, l) with the amplitude a, and the amplitudes from no misfit to the largest one considered
FQ_KINDS <- list(
  quadratic = list(f = function(x, a, l) l * x + a * (x^2 - 1) / sqrt(2), range = c(0, 2)),
  ceiling   = list(f = function(x, a, l) l * pmin(x, a), range = c(5, -2)),
  scurve    = list(f = function(x, a, l) l * x - a * (x^3 - 3 * x) / sqrt(6), range = c(0, 2)),
  wave      = list(f = function(x, a, l) l * x + a * sin(4 * x), range = c(0, 2))
)

# Curve of a kind as a function of the factor
fq_curve <- function(kind, a, l) {
  force(l)
  force(a)
  function(x) FQ_KINDS[[kind]]$f(x, a, l)
}

# Graded probit model that is closest to the probabilities P (nodes x categories): highest
# sum_q w_q sum_k P_qk log p_qk, by Fisher scoring from the slope `b` and the thresholds `tau`. Residual variance 1.
# Far values of x are rare but can have very small p_qk, so the logarithms must be exact there: fs_item() computes both
# tails precisely.
fq_closest <- function(P, b, tau, x = FQ_X, w = FQ_W) {
  K <- ncol(P)
  model <- function(q) fs_item(list(lambda = q[K], theta = 1, tau = list(q[-K])), 1L, x)
  fit   <- function(m) sum((w * P * log(m$p))[P > 0])
  q   <- c(tau, b)
  m   <- model(q)
  now <- fit(m)
  for (step in 1:200) {
    dens <- stats::dnorm(cbind(-Inf, outer(-q[K] * x, q[-K], `+`), Inf))
    grad <- numeric(K)
    info <- matrix(0, K, K)
    for (k in seq_len(K)) {
      d <- matrix(0, length(x), K)                # derivatives of log p_k: thresholds and slope
      if (k < K)  d[, k]      <- dens[, k + 1L] / m$p[, k]
      if (k > 1L) d[, k - 1L] <- -dens[, k] / m$p[, k]
      d[, K] <- x * m$g[, k]
      grad <- grad + drop(crossprod(d, w * P[, k]))
      info <- info + crossprod(d, d * (w * m$p[, k]))
    }
    move <- solve(info, grad)
    if (max(abs(move)) < 1e-9) return(list(b = q[K], tau = q[-K], mu = m$mu))
    # Shorter steps if the thresholds change their order or the fit becomes worse
    for (half in 0:40) {
      new <- q + move / 2^half
      if (!is.unsorted(new[-K], strictly = TRUE)) {
        m        <- model(new)
        next_fit <- fit(m)
        if (is.finite(next_fit) && next_fit >= now - 1e-12) break
      }
    }
    q   <- new
    now <- next_fit
  }
  stop("No closest curve was found.", call. = FALSE)
}

#' Size of a misfit
#'
#' @param f Curve of the latent response, a function of the factor. @param l Loading: the variance of the errors is
#'   1 - l^2. @param tau Thresholds, NULL for a continuous item.
fq_size <- function(f, l, tau = NULL) {
  sys <- f(FQ_X)
  avg <- function(z) sum(FQ_W * z)
  if (is.null(tau)) {
    dev <- sys - avg(sys)
    off <- dev - avg(dev * FQ_X) / avg(FQ_X^2) * FQ_X
    return(sqrt(avg(off^2) / (avg(dev^2) + 1 - l^2)))
  }
  # fs_item() at the values of the curve, with slope 1
  item <- fs_item(list(lambda = 1, theta = 1 - l^2, tau = list(tau)), 1L, sys)
  near <- fq_closest(item$p, l / sqrt(1 - l^2), tau / sqrt(1 - l^2))
  sqrt(avg((item$mu - near$mu)^2) / (avg(item$v) + avg(item$mu^2) - avg(item$mu)^2))
}

#' Amplitude with which a kind of misfit has the wanted size
#'
#' The size does not always grow with the amplitude: a ceiling that is so low that the item hardly depends on the factor
#' is close to a flat line again. The first amplitude from no misfit upwards is taken.
#'
#' @return The amplitude, NA if no amplitude within the range of the kind reaches the size.
fq_amplitude <- function(kind, size, l, tau = NULL) {
  grid <- seq(FQ_KINDS[[kind]]$range[1L], FQ_KINDS[[kind]]$range[2L], length.out = 41L)
  off  <- function(a) fq_size(fq_curve(kind, a, l), l, tau) - size
  for (i in seq_along(grid)[-1L]) {
    if (off(grid[i]) >= 0) return(stats::uniroot(off, sort(grid[i - 1:0]), tol = 1e-7)$root)
  }
  NA_real_
}

# Curves of the last item of ../item-fit-statistics/, as in fs_generate() and fi_generate()
fq_earlier <- function(kind, type) {
  l     <- fi_structure("one04")$lambda[4L]
  share <- fs_size(type, "quadratic")
  a     <- switch(kind, quadratic = , cubic = sqrt(share) * l, ceiling = fs_size(type, "ceiling"),
                  wave = 2 * sqrt(share) * l / FS_WAVE_SD)
  f <- switch(kind, quadratic = fq_curve(kind, a, l * sqrt(1 - share)), cubic = fq_curve("scurve", -a, l),
              fq_curve(kind, a, l))
  list(f = f, a = a, l = l)
}

# Table -------------------------------------------------------------------------------

fq_sizes_table <- function() {
  tau_of  <- function(type, shift) if (fi_is_ord(type)) fi_thresholds(type) + shift
  earlier <- expand.grid(kind = c("quadratic", "ceiling", "cubic", "wave"),
                         type = c("cont", "ord", "ord2s", "ord5", "ord5s"), stringsAsFactors = FALSE)
  earlier <- do.call(rbind, Map(function(kind, type) {
    e <- fq_earlier(kind, type)
    data.frame(part = "earlier", kind = kind, type = type, shift = 0, loading = e$l,
               size = fq_size(e$f, e$l, tau_of(type, 0)), amplitude = e$a)
  }, earlier$kind, earlier$type))
  planned <- expand.grid(size = c(0.05, 0.10, 0.15), loading = c(0.5, 0.8), shift = c(-0.5, 0, 0.5),
                         type = c("cont", "ord2", "ord", "ord5"), kind = names(FQ_KINDS), stringsAsFactors = FALSE)
  planned <- planned[fi_is_ord(planned$type) | planned$shift == 0, ]
  planned$amplitude <- mapply(function(kind, size, loading, type, shift) {
    fq_amplitude(kind, size, loading, tau_of(type, shift))
  }, planned$kind, planned$size, planned$loading, planned$type, planned$shift)
  rbind(earlier, data.frame(part = "planned", planned)[names(earlier)])
}

# Not when the file is sourced
if (sys.nframe() == 0L) {
  tab <- fq_sizes_table()
  tab[c("size", "amplitude")] <- lapply(tab[c("size", "amplitude")], round, 4L)
  con <- file(file.path(Sys.getenv("SIM_ROOT", FQ_DIR), "sizes.csv"), "wb")
  utils::write.csv(tab, con, row.names = FALSE, quote = FALSE, na = "")
  close(con)
  print(stats::xtabs(size ~ type + kind, tab[tab$part == "earlier", ]), digits = 3)
  cat(nrow(tab), "rows,", sum(is.na(tab$amplitude)), "sizes cannot be reached\n")
}
