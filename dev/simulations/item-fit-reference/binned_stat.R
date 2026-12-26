# Binned residual statistic of an item (prototype for the study in README.md)
#
# Residuals y - E[y | eta_hat] are averaged in bins of cases ordered by `by`, the
# model-implied prediction or the factor score, and summarized over the bins:
#   rmsd  root of the weighted mean of the squared mean residuals d;
#   q1    sum of z^2, z = d / sqrt(sum(var) / n^2), var = Var(y | eta_hat).
# (A summary of this name and form is known from item response theory; here it is not
# compared with a chi-square distribution, only with simulated values.)
#
# item_bin_stat()   one item, returns the bins too; the definition of the statistic.
# fi_bin_stats()    the summaries only, for many datasets (columns) and all variants
#                   in one pass; the study uses this one. check.R compares the two.

# Number of bins for n_bins = "auto" (provisional rule)
bin_auto <- function(n_cases, n_distinct) max(2, min(20, floor(n_cases / 50), n_distinct))

# First and last case of each window: width ceiling(N / n_bins), step a quarter of it,
# and one last window that ends at N if the last case is not covered
bin_windows <- function(N, n_bins) {
  w <- ceiling(N / n_bins)
  s <- max(1, floor(w / 4))
  start <- seq(1, N - w + 1, by = s)
  if (start[length(start)] + w - 1 < N) start <- c(start, N - w + 1)
  list(start = start, end = start + w - 1)
}

#' Mean residuals of an item in bins or in a sliding window
#'
#' @param resid Observed minus model-implied value per case.
#' @param by Variable that orders the cases.
#' @param n_bins A number or "auto" (`bin_auto()`).
#' @param method "bins": cases with equal `by` share a bin, empty bins are dropped.
#'   "window": overlapping windows of ceiling(N / n_bins) cases in the (stable) order of
#'   `by`; cases with equal `by` are NOT kept together, their order in the data decides.
#' @param var Model-implied Var(y | eta) per case, or `NULL` (then no z and q1).
#' @return list(bins, rmsd, q1, n, n_bins_used).
item_bin_stat <- function(resid, by, n_bins = 10, method = c("bins", "window"), var = NULL) {
  method <- match.arg(method)
  keep <- !is.na(resid) & !is.na(by)
  resid <- resid[keep]
  by    <- by[keep]
  if (!is.null(var)) var <- var[keep]
  N <- length(resid)
  if (!N) stop("No case with both `resid` and `by`.", call. = FALSE)
  if (identical(n_bins, "auto")) n_bins <- bin_auto(N, length(unique(by)))

  if (method == "bins") {
    r   <- rank(by, ties.method = "max")
    idx <- unname(split(seq_len(N), ceiling(n_bins * r / N)))   # non-empty bins only
  } else {
    o   <- order(by, method = "radix")                          # stable
    win <- bin_windows(N, n_bins)
    idx <- Map(function(a, b) o[a:b], win$start, win$end)
  }
  n    <- lengths(idx)
  bins <- data.frame(
    bin = seq_along(idx), n = n,
    by  = vapply(idx, function(i) mean(by[i]), 0),
    d   = vapply(idx, function(i) mean(resid[i]), 0)
  )
  if (!is.null(var)) bins$z <- bins$d / sqrt(vapply(idx, function(i) sum(var[i]), 0) / n^2)
  list(
    bins = bins,
    rmsd = if (method == "bins") sqrt(sum(n / N * bins$d^2)) else sqrt(mean(bins$d^2)),
    q1   = if (is.null(var)) NA_real_ else sum(bins$z^2),
    n    = N,
    n_bins_used = nrow(bins)
  )
}

# Fast path -------------------------------------------------------------------------

# Order of the cases within every column of `by` (N x M, no NA), with the first position
# of the group of equal values each sorted position belongs to
fi_order <- function(by) {
  N   <- nrow(by)
  M   <- ncol(by)
  col <- rep(seq_len(M), each = N)
  o   <- order(col, by, method = "radix")              # stable within columns
  s   <- by[o]
  new <- c(TRUE, s[-1L] != s[-length(s)])
  new[(seq_len(M) - 1L) * N + 1L] <- TRUE
  first <- cummax(ifelse(new, seq_along(s), 0L)) - (col - 1L) * N
  list(o = o, N = N, M = M, new = new, first = matrix(first, N, M),
       n_distinct = colSums(matrix(new, N, M)))
}

# Does `x` order the cases exactly as `ord` does, with the same groups of equal values?
fi_same_order <- function(ord, x) {
  s  <- x[ord$o]
  d  <- s[-1L] - s[-length(s)]
  at <- (seq_len(ord$M - 1L)) * ord$N                  # steps from one column to the next
  up <- ord$new[-1L]
  ok <- (up & d > 0) | (!up & d == 0)
  if (length(at)) ok[at] <- TRUE
  all(ok)
}

# Variants of the statistic computed by fi_bin_stats()
FI_NBINS <- c("5", "10", "20", "auto")
fi_stat_variants <- function() {
  expand.grid(stat = c("rmsd", "q1"), n_bins = FI_NBINS, method = c("bins", "window"),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' Summaries of all variants for the columns of a matrix of residuals
#'
#' @param resid,var N x M matrices without NA: one dataset (or draw) per column.
#' @param ord `fi_order()` of the N x M matrix of the ordering variable.
#' @return Matrix M x 16, columns in the order of `fi_stat_variants()`.
fi_bin_stats <- function(resid, var, ord) {
  N <- ord$N
  M <- ord$M
  # Cumulative sums within columns, with a row of zeros on top
  cum <- function(x) {
    x  <- matrix(x[ord$o], N, M)
    cs <- matrix(cumsum(x), N, M)
    rbind(0, cs - rep(c(0, cs[N, -M]), each = N))
  }
  Cr <- cum(resid)
  Cv <- cum(var)
  offset <- (seq_len(M) - 1L) * (N + 1L)

  # to, from: (bins x M) matrices of positions; the bin holds from + 1, ..., to
  summaries <- function(from, to, weighted) {
    # as.vector(): R would read a matrix with M = 2 columns as (row, column) pairs
    at <- function(C, i) matrix(C[as.vector(i) + 1L + rep(offset, each = nrow(i))], nrow(i), M)
    n  <- to - from
    sr <- at(Cr, to) - at(Cr, from)
    z2 <- sr^2 / (at(Cv, to) - at(Cv, from))           # (sum r / n)^2 / (sum v / n^2)
    d2 <- (sr / n)^2
    empty <- n == 0L
    z2[empty] <- 0
    d2[empty] <- 0
    cbind(if (weighted) sqrt(colSums(n * d2) / N) else sqrt(colMeans(d2)), colSums(z2))
  }
  one <- function(nb, method, cols) {
    if (method == "window") {
      win <- bin_windows(N, nb)
      k   <- length(win$start)
      return(summaries(matrix(win$start - 1L, k, M), matrix(win$end, k, M), FALSE))
    }
    # Case at sorted position i is in bin ceiling(nb * r / N), r = last position of its
    # group of equal values. Bins 1..k end at the last group that ends at or before
    # floor(k * N / nb), i.e. just before the group that holds the next position.
    cut <- floor(seq_len(nb - 1) * N / nb)
    to  <- rbind(ord$first[cut + 1L, , drop = FALSE] - 1L, N)
    summaries(rbind(0L, to[-nb, , drop = FALSE]), to, TRUE)
  }

  nb_auto <- vapply(ord$n_distinct, function(k) bin_auto(N, k), 0)
  out <- NULL
  for (method in c("bins", "window")) {
    done <- list()
    for (nb in FI_NBINS[FI_NBINS != "auto"]) done[[nb]] <- one(as.numeric(nb), method)
    res <- matrix(NA_real_, M, 2L)
    for (nb in unique(nb_auto)) {
      s <- done[[as.character(nb)]]
      if (is.null(s)) s <- one(nb, method)
      res[nb_auto == nb, ] <- s[nb_auto == nb, ]
    }
    out <- cbind(out, do.call(cbind, done), res)
  }
  unname(out)
}
