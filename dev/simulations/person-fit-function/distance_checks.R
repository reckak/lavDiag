# Accuracy and speed of the calculations of person_fit(): the distance (R/person_fit_distance.R), its settings,
# lavaan in comparison, and the smoothing over the scores (R/person_fit_helpers.R). Not the study of README.md: no
# model is fitted here except to compare with lavaan, and the parameters are known.
#   Rscript dev/simulations/person-fit-function/distance_checks.R > dev/simulations/person-fit-function/distance_checks.log
# About 15 minutes. One section only, or some cases of sections 1, 2, 6, 8 and 9, so that several can run at the same
# time:
#   Rscript dev/simulations/person-fit-function/distance_checks.R <section 1 to 9> [<cases, names in `models` (1, 2),
#   `scales` (6), `mixtures` (8) or `measured` (9)>]
# distance_checks.log is put together from such runs, up to four at the same time, so its times are those of a busy
# computer. The settings that are fixed inside the package are changed in the namespace that load_all() makes.

pkgload::load_all(".", quiet = TRUE)
ns    <- asNamespace("lavDiag")
args  <- commandArgs(TRUE)
wants <- function(section) !length(args) || args[1L] == section
cases <- function(all) if (length(args) > 1L) intersect(args[-1L], all) else all
rms   <- function(x) sqrt(mean(x^2))
timed <- function(expr) system.time(expr)[["elapsed"]]
say   <- function(...) cat(sprintf(...), sep = "")
options(width = 120)
# Another value of a constant or function of the package while `expr` is computed
with_value <- function(name, value, expr) {
  old <- get(name, ns)
  put <- function(x) {
    unlockBinding(name, ns)
    assign(name, x, ns)
  }
  on.exit(put(old))
  put(value)
  force(expr)
}

if (!length(args) || (args[1L] == "1" && length(args) < 3L && args[length(args)] %in% c("1", "one12"))) {
  say("lavaan %s, mgcv %s - %s\n", format(utils::packageVersion("lavaan")), format(utils::packageVersion("mgcv")),
      R.version.string)
}

# Models and persons --------------------------------------------------------------------

five   <- stats::qnorm(c(0.1, 0.3, 0.7, 0.9))
skewed <- stats::qnorm(c(0.4, 0.7, 0.85, 0.95))
# q factors with `per` items each, loadings evenly spaced within a factor, thresholds `cuts` shifted by `shift` in turn
simple <- function(q, per, cuts, lo = 0.5, hi = 0.8, r = 0.3, shift = c(-0.5, 0, 0.5)) {
  p <- q * per
  L <- matrix(0, p, q)
  L[cbind(seq_len(p), rep(seq_len(q), each = per))] <- seq(lo, hi, length.out = per)
  list(L = L, nu = rep(0, p), Theta = diag(1 - rowSums(L^2)), tau = lapply(rep_len(shift, p), function(s) cuts + s),
       ord = rep(TRUE, p), alpha = rep(0, q), Phi = diag(q) * (1 - r) + r)
}
correlated <- function(par, pairs, r) {
  for (k in seq_len(nrow(pairs))) {
    i <- pairs[k, 1L]
    j <- pairs[k, 2L]
    par$Theta[i, j] <- par$Theta[j, i] <- r * sqrt(par$Theta[i, i] * par$Theta[j, j])
  }
  par
}
continuous <- function(par, items) {
  par$tau[items] <- list(NULL)
  par$ord[items] <- FALSE
  par
}
bifactor <- function(cuts) {
  par <- simple(4L, 3L, cuts)
  par$L[] <- 0
  par$L[, 1L] <- seq(0.5, 0.75, length.out = 12L)
  par$L[cbind(1:12, rep(2:4, each = 4L))] <- rep_len(c(0.3, 0.5, 0.4, 0.45), 12L)
  par$Phi   <- diag(4L)
  par$Theta <- diag(1 - rowSums(par$L^2))
  par
}
models <- list(
  one12     = simple(1L, 12L, five),
  one60     = simple(1L, 60L, five),
  three12s  = simple(3L, 4L, skewed),
  ten30     = simple(10L, 3L, five),
  bifactor  = bifactor(five),
  mixed     = correlated(continuous(simple(2L, 6L, five), c(3:6, 10:12)), cbind(c(1, 3), c(8, 9)), 0.4),
  pairs35   = correlated(simple(1L, 12L, five), cbind(seq(1, 11, 2), seq(2, 12, 2)), 0.35),
  pairs60b  = correlated(simple(1L, 12L, 0), cbind(c(1, 7), c(2, 8)), 0.6),
  steep1b   = simple(1L, 12L, 0, 0.9, 0.98),
  steep3b   = simple(3L, 4L, 0, 0.9, 0.98)
)
about <- c(one12 = "1 factor, 12 items, 5 categories", one60 = "1 factor, 60 items, 5 categories",
           three12s = "3 factors, 12 items, 5 skewed categories", ten30 = "10 factors, 30 items, 5 categories",
           bifactor = "bifactor, 12 items, 5 categories", mixed = "2 factors, mixed, 2 correlated errors, 15% missing",
           pairs35 = "1 factor, 6 pairs with errors r = .35", pairs60b = "1 factor, 2 categories, 2 pairs, r = .6",
           steep1b = "1 factor, 2 categories, loadings to .98", steep3b = "3 factors, 2 categories, loadings to .98")

persons <- function(par, n, missing = 0) {
  y <- .item_fit_simulate(list(par), list(matrix(0, n, nrow(par$L))))[[1L]]
  y[matrix(stats::runif(length(y)), n) < missing] <- NA
  y
}
answers <- function(name, n = 1000L) {
  set.seed(1)
  persons(models[[name]], n, if (name == "mixed") 0.15 else 0)
}

# Reference: many plain quasi-random nodes at the mode, 1.3 times as wide as the normal approximation there; with one
# dimension an even grid of 2001 points over +-9 SD
reference <- function(y, par, R = 8192L) {
  mod <- .person_fit_model(par)
  K   <- ncol(mod$W)
  if (K == 1L) {
    mod$nodes <- list(z = matrix(seq(-9, 9, length.out = 2001L)), log_q = numeric(2001L))
  } else {
    g <- 2
    for (i in 1:60) g <- (1 + g)^(1 / (K + 1))
    u <- 0.5 + outer(seq_len(R), g^-seq_len(K))
    z <- stats::qnorm(u - floor(u))
    mod$nodes <- list(z = 1.3 / .person_fit_widen * z, log_q = -rowSums(z^2) / 2)
  }
  with_value(".person_fit_cells", 4e6, .person_fit_distance(y, mod))
}
distance <- function(y, par) .person_fit_distance(y, .person_fit_model(par))

if (wants("1")) {
  if (length(args) < 2L || args[2L] == "one12") {
    cat("\n1. .person_fit_distance() against a reference with 8192 nodes (one dimension: 2001), 1000 persons per model\n",
        "   K: variables of the integral. Errors in SDs of d2. `reference`: RMS difference of two references (4096 nodes)\n",
        "   scores: largest error of a factor score (SD of the factors: 1). `highest`: highest category of every item\n", sep = "")
  }
  for (name in cases(names(models))) {
    par  <- models[[name]]
    y    <- answers(name)
    mine <- distance(y, par)
    ref  <- reference(y, par)
    sd_d <- stats::sd(ref$d2)
    e    <- (mine$d2 - ref$d2) / sd_d
    K    <- ncol(.person_fit_model(par)$W)
    self <- if (K > 1L) rms((reference(y[1:200, ], par, 4096L)$d2 - ref$d2[1:200]) / sd_d) else NA
    top  <- matrix(ifelse(par$ord, lengths(par$tau) + 1, 2), 1L)
    say("   %-8s %-51s K %2d, df %2d, SD %.2f | RMS %.4f, mean %+.4f, largest %.3f | reference %.4f | scores %.3f | highest: %.3f, reference %.3f\n",
        name, about[[name]], K, mine$df[1L], sd_d, rms(e), mean(e), max(abs(e)), self,
        max(abs(mine$scores - ref$scores)), distance(top, par)$d2, reference(top, par)$d2)
  }
}

if (wants("2")) {
  widen <- c(1, 1.05, 1.1, 1.2)
  if (length(args) < 2L || args[2L] == "one12") {
    cat("\n2. The settings: RMS error in SDs of d2 by widening and number of nodes (person_fit(): 1.05, 32)\n")
    say("   %-8s | %-27s | %s\n   %-8s | %s | %s\n", "", "32 nodes (ten30: 40)", "64 nodes", "", paste(sprintf("%6.2f", widen), collapse = " "),
        paste(sprintf("%6.2f", widen), collapse = " "))
  }
  more <- eval(parse(text = gsub("32L", "64L", deparse(ns$.person_fit_nodes))), ns)
  for (name in cases(names(models))) {
    par <- models[[name]]
    y   <- answers(name)
    ref <- reference(y, par)$d2
    run <- function(w) with_value(".person_fit_widen", w, rms(distance(y, par)$d2 - ref) / stats::sd(ref))
    a   <- vapply(widen, run, 0)
    b   <- with_value(".person_fit_nodes", more, vapply(widen, run, 0))
    say("   %-8s | %s | %s\n", name, paste(sprintf("%.4f", a), collapse = " "), paste(sprintf("%.4f", b), collapse = " "))
  }
}

# Fits for the comparison with lavaan ------------------------------------------------------

group_of <- function(fit) {
  info <- model_info(fit)
  y    <- .item_fit_data(fit, info)
  list(y = y[[1L]], par = .item_fit_params(fit, info, y)[[1L]])
}
of_lavaan <- function(fit, ...) {
  as.numeric(attr(lavaan::lavPredict(fit, type = "resid", method = "ML", mdist = TRUE, ...), "mdist")[[1L]])
}
frame <- function(y) stats::setNames(as.data.frame(y), paste0("y", seq_len(ncol(y))))

if (wants("3")) {
  cat("\n3. lavPredict(mdist = TRUE) for ordinal and mixed items, estimated parameters, 50 persons: RMS and largest error\n",
      "   (SDs of d2) against the reference of section 1, and milliseconds per person\n", sep = "")
  syntax <- c(one12 = paste("f =~", paste0("y", 1:12, collapse = " + ")),
              three12s = "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8\n f3 =~ y9 + y10 + y11 + y12",
              mixed = "f1 =~ y1 + y2 + y3 + y4 + y5 + y6\n f2 =~ y7 + y8 + y9 + y10 + y11 + y12\n y1 ~~ y8\n y3 ~~ y9")
  for (name in names(syntax)) {
    y   <- frame(answers(name))
    fit <- lavaan::cfa(syntax[[name]], y, ordered = names(y)[models[[name]]$ord], std.lv = TRUE,
                       missing = if (anyNA(y)) "pairwise" else "listwise")
    x   <- group_of(fit)
    # the first persons who together chose every category, which lavPredict(newdata = ) needs
    some <- union(1:50, unlist(lapply(which(models[[name]]$ord), function(j) match(1:5, y[[j]]))))
    ref  <- reference(x$y[some, ], x$par)$d2[1:50]
    sd_d <- stats::sd(distance(x$y, x$par)$d2)
    show <- function(what, d, sec, n) say("   %-8s %-22s RMS %.4f, largest %.3f, %8.3f ms\n", name, what,
                                          rms((d - ref) / sd_d), max(abs(d - ref)) / sd_d, 1000 * sec / n)
    mod  <- .person_fit_model(x$par)
    all  <- persons(x$par, 20000L)
    sec  <- timed(.person_fit_distance(all, mod))
    show("person_fit()", .person_fit_distance(x$y[1:50, ], mod)$d2, sec, 20000)
    for (draws in c(2000L, 20000L)) {
      set.seed(1)
      sec <- timed(d <- of_lavaan(fit, newdata = y[some, ], mdist_draws = draws))
      show(paste("lavaan,", draws, "draws"), d[1:50], sec, length(some))
    }
  }
}

if (wants("4")) {
  cat("\n4. Continuous items: lavaan ", format(utils::packageVersion("lavaan")), " against person_fit(), estimated parameters, 1000 persons\n", sep = "")
  compare <- function(what, fit, rows = TRUE) {
    x <- group_of(fit)
    d <- .person_fit_distance(x$y, .person_fit_model(x$par))
    e <- abs(d$d2 - of_lavaan(fit))[rows]
    say("   %-66s %4d persons, largest difference %.2g\n", what, length(e), max(e))
    invisible(c(x, d))
  }
  three <- "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8\n f3 =~ y9 + y10 + y11 + y12"
  par   <- continuous(correlated(simple(3L, 4L, five), cbind(1, 5), 0.4), 1:12)
  set.seed(1)
  y    <- frame(persons(par, 1000L))
  gaps <- y
  gaps[matrix(stats::runif(12000), 1000L) < 0.15] <- NA
  gaps[1:20, 1:4] <- NA
  seen   <- !is.na(gaps)
  no_f1  <- rowSums(seen[, 1:4]) == 0
  usual  <- rowSums(seen[, 1:4]) > 0 & rowSums(seen[, 5:8]) > 0 & rowSums(seen[, 9:12]) > 0
  half   <- usual & seen[, 1L] != seen[, 5L]
  with_r <- paste(three, "\n y1 ~~ y5")
  compare("complete answers, correlated errors of items 1 and 5", lavaan::cfa(with_r, y, meanstructure = TRUE))
  compare("15% missing, no correlated errors, an item of every factor", lavaan::cfa(three, gaps, missing = "ml"), usual)
  fit <- lavaan::cfa(with_r, gaps, missing = "ml")
  compare("15% missing, correlated errors, items 1 and 5 both or neither", fit, usual & !half)
  x <- compare("15% missing, correlated errors, one of the items 1 and 5", fit, half)
  # The definition itself: r' V^- r with the residuals r of Bartlett's scores and their covariance matrix V
  by_definition <- vapply(which(half), function(i) {
    o  <- seen[i, ]
    L  <- x$par$L[o, ]
    Th <- x$par$Theta[o, o]
    Ti <- solve(Th)
    C  <- diag(sum(o)) - L %*% solve(t(L) %*% Ti %*% L, t(L) %*% Ti)
    r  <- C %*% (x$y[i, o] - x$par$nu[o])
    e  <- eigen(C %*% Th %*% t(C), symmetric = TRUE)
    k  <- seq_len(sum(o) - 3L)
    sum(crossprod(e$vectors[, k], r)^2 / e$values[k])
  }, 0)
  say("      the same persons, person_fit() against r' V^- r with the covariance matrix V of the residuals r: %.2g\n",
      max(abs(by_definition - x$d2[half])))
  say("   no item of factor 1: %d persons, lavaan %s; person_fit() mean %.2f, mean of df %.2f\n", sum(no_f1),
      paste(unique(signif(of_lavaan(fit)[no_f1], 3)), collapse = " "), mean(x$d2[no_f1]), mean(x$df[no_f1]))

  par     <- continuous(simple(4L, 3L, five), 1:12)
  par$Phi <- tcrossprod(c(0.8, 0.7, 0.6, 0.7))
  diag(par$Phi) <- 1
  y   <- frame(persons(par, 1000L))
  fit <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6\n f3 =~ y7 + y8 + y9\n f4 =~ y10 + y11 + y12\n g =~ f1 + f2 + f3 + f4",
                     y, meanstructure = TRUE)
  x   <- group_of(fit)
  d   <- distance(x$y, x$par)
  say("   second-order factor, 12 items, 4 factors: mean of person_fit() %.2f (df %d), of lavaan %.2f\n", mean(d$d2), d$df[1L],
      mean(of_lavaan(fit)))
}

if (wants("5")) {
  cat("\n5. Seconds for 100,000 persons in one process, distances only\n")
  for (name in names(models)) {
    y   <- answers(name, 100000L)
    mod <- .person_fit_model(models[[name]])
    say("   %-8s %-51s %5.1f s, %6d distinct patterns\n", name, about[[name]], timed(.person_fit_distance(y, mod)),
        sum(!duplicated(vctrs::vec_group_id(y))))
  }
}

# Smoothing over the scores ---------------------------------------------------------------

scales <- list(
  two12         = simple(1L, 12L, 0),
  two12similar  = simple(1L, 12L, 0, shift = c(-0.2, 0, 0.2)),
  three12c3     = simple(3L, 4L, stats::qnorm(1:2 / 3)),
  one12c3       = simple(1L, 12L, stats::qnorm(1:2 / 3)),
  one12c5       = simple(1L, 12L, five)
)
about6 <- c(two12 = "1 factor, 2 categories, thresholds -.5, 0, .5", two12similar = "1 factor, 2 categories, thresholds -.2, 0, .2",
            three12c3 = "3 factors, 3 categories", one12c3 = "1 factor, 3 categories", one12c5 = "1 factor, 5 categories")
if (wants("6")) {
  n_own <- 20000L
  n_sim <- 100000L
  if (length(args) < 2L || args[2L] == names(scales)[1L]) {
    cat("\n6. p-values of `conditional` with other smoothing, 12 items, 20,000 persons who follow the model, 100,000 simulated ones,\n",
        "   known parameters. RMS difference from the default (k = 10) of the p-values between .02 and .10, and share of persons\n",
        "   with another decision at .05. `new persons`: the default with other simulated persons (error of the simulation)\n", sep = "")
  }
  # Natural splines with 9 degrees of freedom per factor, least squares and gamma regression, without a penalty
  splines <- function(job) {
    own  <- seq_len(job$n_own)
    nu   <- 2 / (9 * job$df)
    x    <- as.data.frame(job$scores)
    names(x) <- paste0("s", seq_along(x))
    x$u  <- ((job$d2 / job$df)^(1 / 3) - (1 - nu)) / sqrt(nu)
    rhs  <- paste0("splines::ns(", setdiff(names(x), "u"), ", df = 9)")
    sim  <- x[-own, ]
    avg  <- stats::lm(stats::reformulate(rhs, "u"), sim)
    sim$sq <- stats::residuals(avg)^2 + 1e-8
    var  <- stats::glm(stats::reformulate(rhs, "sq"), stats::Gamma("log"), sim, start = c(0, numeric(9 * ncol(job$scores))))
    list(z = (x$u - stats::predict(avg, x)) / sqrt(stats::predict(var, x, type = "response")))
  }
  terms_k <- function(k) {
    original <- ns$.person_fit_terms
    function(...) {
      out <- original(...)
      out$labels <- sub("k = 10)", sprintf("k = %d)", k), out$labels, fixed = TRUE)
      out
    }
  }
  for (name in cases(names(scales))) {
    par <- scales[[name]]
    set.seed(1)
    own <- persons(par, n_own)
    job <- function() {
      d <- distance(rbind(own, persons(par, n_sim)), par)
      list(d2 = d$d2, scores = d$scores, df = d$df[1L], n_own = n_own,
           gone = matrix(0, n_own + n_sim, ncol(par$L)))
    }
    p_of <- function(z) .person_fit_p(z[seq_len(n_own)], z[-seq_len(n_own)])
    one  <- job()
    base <- .person_fit_standardize(one)
    p0   <- p_of(base$z)
    near <- p0 >= 0.02 & p0 <= 0.10
    other <- list(`k = 5` = with_value(".person_fit_terms", terms_k(5L), .person_fit_standardize(one)),
                  `k = 20` = with_value(".person_fit_terms", terms_k(20L), .person_fit_standardize(one)),
                  `natural splines` = splines(one), `new persons` = .person_fit_standardize(job()))
    say("   %s: %s; scores explain %.2f of the variance\n      %-16s flagged %.4f\n", name, about6[[name]], base$explained, "default",
        mean(p0 <= 0.05))
    for (what in names(other)) {
      p <- p_of(other[[what]]$z)
      say("      %-16s flagged %.4f, RMS difference %.4f, other decision %.4f\n", what, mean(p <= 0.05), rms(p[near] - p0[near]),
          mean((p <= 0.05) != (p0 <= 0.05)))
    }
  }
}

# Scales on which the scores leave nothing to compare ----------------------------------------

if (wants("7")) {
  cat("\n7. Share of the variance of the (transformed) distances that the scores explain, 100,000 simulated persons, known\n",
      "   parameters, loadings from .5 to .8 per factor. Above .90 `conditional` stops with an error\n", sep = "")
  three  <- stats::qnorm(1:2 / 3)
  binary <- "2 categories, thresholds -.5, 0, .5"
  scale  <- function(q, per, cuts, what, ...) {
    list(par = simple(q, per, cuts, ...), what = sprintf("%d factor%s, %2d items, %s", q, if (q > 1L) "s" else "", q * per, what))
  }
  short <- c(
    lapply(c(3L, 4L, 6L, 12L, 24L), scale, q = 1L, cuts = 0, what = binary),
    lapply(c(6L, 12L, 24L), scale, q = 1L, cuts = 0, what = "2 categories, all thresholds 0", shift = 0),
    lapply(c(3L, 4L, 6L), scale, q = 1L, cuts = three, what = "3 categories"),
    lapply(c(3L, 4L, 6L), scale, q = 1L, cuts = five, what = "5 categories"),
    lapply(c(0, 0.3), function(r) scale(2L, 2L, 0, paste0(binary, sprintf(", correlation %.1f", r)), r = r))
  )
  for (x in short) {
    set.seed(1)
    n_own <- 1000L                                       # needed by the function, without influence on the share
    y <- persons(x$par, n_own + 100000L)
    d <- distance(y, x$par)
    z <- .person_fit_standardize(list(d2 = d$d2, scores = d$scores, df = d$df[1L], n_own = n_own,
                                      gone = matrix(0, nrow(y), ncol(x$par$L))))
    say("   %-73s df %2d | explained %.3f%s\n", x$what, d$df[1L], z$explained, if (is.null(z$z)) " | stops" else "")
  }
}

# Items with two categories and the reference `marginal` ---------------------------------------

# `items` items of one factor, `two` of them with two categories and spread evenly, the others with the thresholds
# `cuts` (NULL: continuous)
mixture <- function(items, two, cuts, others) list(items = items, two = two, cuts = cuts, others = others)
three    <- stats::qnorm(1:2 / 3)
mixtures <- c(
  lapply(c(0L, 6L, 8L, 10L, 11L, 12L), mixture, items = 12L, cuts = five, others = "5 categories"),
  lapply(c(0L, 6L, 10L), mixture, items = 12L, cuts = three, others = "3 categories"),
  lapply(c(6L, 11L), mixture, items = 12L, cuts = NULL, others = "continuous"),
  list(mixture(12L, 0L, skewed, "5 skewed categories")),
  lapply(c(0L, 3L, 5L, 6L), mixture, items = 6L, cuts = five, others = "5 categories"),
  lapply(c(20L, 22L, 24L), mixture, items = 24L, cuts = five, others = "5 categories")
)
names(mixtures) <- vapply(mixtures, function(x) {
  paste(x$items, x$two, if (is.null(x$cuts)) "cont" else if (identical(x$cuts, skewed)) "5s" else length(x$cuts) + 1L, sep = "_")
}, "")
mixture_par <- function(x) {
  par    <- simple(1L, x$items, 0)
  is_two <- seq_len(x$items) %in% round(seq(1, x$items, length.out = max(x$two, 1L)))[seq_len(x$two)]
  stopifnot(sum(is_two) == x$two)
  if (is.null(x$cuts)) return(continuous(par, !is_two))
  par$tau[!is_two] <- lapply(par$tau[!is_two], `+`, x$cuts)
  par
}
if (wants("8")) {
  n <- 60000L
  if (length(args) < 2L || args[2L] == names(mixtures)[1L]) {
    cat("\n8. `marginal` if only some items have two categories: share with p <= .05 of 60,000 persons who follow the model, 60,000\n",
        "   simulated ones, known parameters, one factor, loadings from .5 to .8. By true factor value (borders -2, -1, 0, 1, 2).\n",
        "   `kept`: overall .04 to .06, and .025 to .075 in the four inner groups\n", sep = "")
  }
  for (name in cases(names(mixtures))) {
    x    <- mixtures[[name]]
    par  <- mixture_par(x)
    set.seed(1)
    eta <- stats::rnorm(2L * n)
    y   <- outer(eta, par$L[, 1L]) + matrix(stats::rnorm(2L * n * x$items), 2L * n) * rep(sqrt(diag(par$Theta)), each = 2L * n)
    for (j in which(par$ord)) y[, j] <- findInterval(y[, j], par$tau[[j]]) + 1
    d    <- distance(y, par)$d2
    own  <- seq_len(n)
    flag <- .person_fit_p(d[own], d[-own]) <= 0.05
    by   <- tapply(flag, factor(findInterval(eta[own], -2:2) + 1L, 1:6), mean)
    kept <- mean(flag) >= 0.04 && mean(flag) <= 0.06 && all(by[2:5] >= 0.025 & by[2:5] <= 0.075)
    say("   %2d items, %2d with 2 categories, the others: %-19s | overall %.3f | %s | %s\n", x$items, x$two,
        if (x$two == x$items) "-" else x$others, mean(flag), paste(sprintf("%.3f", by), collapse = " "), if (kept) "kept" else "not kept")
  }
}

# What person_fit() measures about the reference `marginal` ------------------------------------

# Every element of `measured` is a function that returns a list of cases with `par`, `what` and, except for the further
# scales, `study`: the verdict of the study for the reference with all persons, empty for the scales of section 8
study_cases <- function() {
  dir <- file.path("dev", "simulations")
  env <- new.env(parent = globalenv())
  sys.source(file.path(dir, "person-fit-function", "common.R"), envir = env)
  old <- utils::read.csv(file.path(dir, "person-fit", "results_parts2to4", "level.csv"))
  old <- old[old$statistic == "overall" & old$reference == "pop" & old$version == "none" & old$part == 2 &
               old$N == 1000 & grepl("_none$", old$cell), ]
  new <- utils::read.csv(file.path(dir, "person-fit-function", "results", "level.csv"))
  new <- new[new$test == "marginal", ]
  all <- rbind(old[c("model", "type", "kept")], new[c("model", "type", "kept")])
  all <- all[!duplicated(all[c("model", "type")]), ]
  out <- lapply(seq_len(nrow(all)), function(i) {
    model <- all$model[i]
    type  <- all$type[i]
    pars  <- if (type != "ord10" && model %in% names(env$PF$PF_MODELS)) {
      q <- env$PF$pf_population(model, type)
      L <- matrix(0, length(q$factor), max(q$factor))
      L[cbind(seq_along(q$factor), q$factor)] <- q$lambda
      list(list(L = L, Theta = diag(q$theta), tau = q$tau, alpha = rep(0, ncol(L)), Phi = q$Phi))
    } else {
      env$fp_population(model, type)
    }
    lapply(seq_along(pars), function(g) {
      p <- pars[[g]]
      p$nu  <- rep(0, nrow(p$L))
      p$ord <- !vapply(p$tau, is.null, NA)
      list(par = p, what = paste0(model, " ", type, if (length(pars) > 1L) paste0(", group ", g)),
           study = if (all$kept[i]) "kept" else "not kept")
    })
  })
  do.call(c, out)
}
percent <- list(
  ord2 = c(50, 50), ord2s = c(80, 20), ord3 = c(1, 1, 1), ord3s = c(60, 30, 10), ord4 = c(15, 35, 35, 15),
  ord4m = c(10, 25, 40, 25), ord5 = c(10, 20, 40, 20, 10), ord5m = c(5, 15, 25, 35, 20), ord5s = c(40, 30, 15, 10, 5),
  ord7 = c(5, 10, 20, 30, 20, 10, 5), ord7m = c(3, 7, 12, 18, 25, 22, 13),
  equal4 = rep(25, 4), equal5 = rep(20, 5), equal7 = rep(1, 7), equal10 = rep(1, 10), flat5 = c(15, 22, 26, 22, 15),
  ends5 = c(30, 15, 10, 15, 30)
)
further <- function(...) {
  function() {
    lapply(list(...), function(x) {
      share <- percent[[x[[3L]]]]
      cuts  <- stats::qnorm(utils::head(cumsum(share / sum(share)), -1L))
      what  <- if (x[[3L]] == "ord3") "33/33/33" else if (all(share == 1)) paste(length(share), "equal categories") else
        paste(share, collapse = "/")
      list(par = simple(x[[1L]], x[[2L]], cuts), what = sprintf("%2d x %2d items, %s", x[[1L]], x[[2L]], what))
    })
  }
}
# The rule of the studies for the persons that persons(par, nrow) draws after set.seed(1), by their true factor values:
# these are the first numbers that it draws
verdict <- function(par, d2) {
  n <- length(d2)
  q <- ncol(par$L)
  set.seed(1)
  eta   <- matrix(stats::rnorm(n * q), n) %*% chol(par$Phi)
  flag  <- .person_fit_p(d2, d2) <= 0.05
  share <- tapply(flag, factor(findInterval(rowSums(eta) / sqrt(sum(par$Phi)), -2:2), 1:4), mean)
  if (q > 1L) {
    far   <- stats::mahalanobis(eta, rep(0, q), par$Phi)
    share <- c(share, tapply(flag, factor(findInterval(far, stats::qchisq(c(0.5, 0.8, 0.95), q)), 0:2), mean))
  }
  if (mean(flag) >= 0.04 && mean(flag) <= 0.06 && all(share >= 0.025 & share <= 0.075)) "kept" else "not kept"
}
measured <- list(
  studies  = study_cases,
  mixtures = function() lapply(mixtures, function(x) {
    list(par = mixture_par(x), study = "",
         what = sprintf("%2d items, %2d with 2%s", x$items, x$two, if (x$two < x$items) paste0(", ", x$others) else ""))
  }),
  one      = further(list(1, 4, "ord5"), list(1, 8, "ord4"), list(1, 8, "ord4m"), list(1, 8, "ord5m"), list(1, 12, "ord5m"),
                     list(1, 20, "ord5m"), list(1, 12, "ord4"), list(1, 12, "ord4m"), list(1, 12, "ord7"),
                     list(1, 12, "ord7m"), list(1, 8, "ord3"), list(1, 20, "ord3"), list(1, 12, "ord3s"),
                     list(1, 12, "ord2s")),
  several  = further(list(2, 5, "ord5"), list(2, 5, "ord5m"), list(3, 4, "ord5m"), list(3, 4, "ord4"), list(3, 4, "ord7"),
                     list(5, 4, "ord5"), list(5, 4, "ord5m"), list(5, 4, "ord5s"), list(5, 4, "ord7"), list(5, 6, "ord5"),
                     list(10, 3, "ord5"), list(3, 6, "ord2"), list(3, 6, "ord3"), list(5, 4, "ord2")),
  equal    = further(list(1, 12, "equal4"), list(1, 8, "equal5"), list(1, 12, "equal5"), list(1, 20, "equal5"),
                     list(1, 12, "equal7"), list(1, 12, "equal10"), list(1, 12, "flat5"), list(1, 12, "ends5"),
                     list(3, 4, "equal4"), list(3, 4, "equal5"), list(3, 4, "equal7"), list(3, 4, "flat5"),
                     list(3, 4, "ends5"), list(3, 3, "equal5"), list(5, 4, "equal5"), list(3, 3, "ord5"))
)
if (wants("9")) {
  if (length(args) < 2L || args[2L] == names(measured)[1L]) {
    cat("\n9. What person_fit() measures about `marginal` (.person_fit_shares()): share with p <= .05 among 100,000 simulated\n",
        "   persons, known parameters, in groups by factor scores: four by the first principal component (borders -2, -1, 0,\n",
        "   1, 2) and, with several factors, three by the squared distance from the mean (below its quantiles .5, .8, .95).\n",
        "   `warns`: a share is below .025 or above .075 by more than two standard errors. Last columns: share of warnings\n",
        "   in 40 random subsets of 1000 and of 5000 simulated persons.\n",
        "   `kept` or `not kept`: whether the rule of the studies holds by true factor values. For the models of the studies\n",
        "   it is the verdict of the study; section 8 has it for its scales; for the further scales it is computed from the\n",
        "   same 100,000 persons: overall .04 to .06, and .025 to .075 in the four inner groups of the standardized sum of\n",
        "   the factors and, with several factors, in three groups by the squared distance of the factor values from their\n",
        "   mean (below the quantiles .5, .8, .95 of chi-square).\n", sep = "")
  }
  title <- c(studies = "Models of the studies",
             mixtures = "Scales of section 8, categories of the other items",
             one = "Further scales with one factor, percentages of the categories if the shift of the thresholds is 0",
             several = "Further scales, factors x items per factor",
             equal = "Further scales whose categories are used about equally often")
  for (name in cases(names(measured))) {
    say("   %s\n", title[[name]])
    for (x in measured[[name]]()) {
      n <- 100000L
      set.seed(1)
      d    <- distance(persons(x$par, n), x$par)
      all  <- .person_fit_shares(d$d2, d$scores)
      rule <- if (is.null(x$study)) withr::with_preserve_seed(verdict(x$par, d$d2)) else x$study
      some <- function(size) {
        mean(replicate(40L, {
          i <- sample.int(n, size)
          any(.person_fit_shares(d$d2[i], d$scores[i, , drop = FALSE])$unequal)
        }))
      }
      say("     %-40s %-8s | %-5s | %-41s | 1000: %3.0f%%, 5000: %3.0f%%\n", x$what, rule,
          if (any(all$unequal)) "warns" else "-", paste(sprintf("%.3f", all$share), collapse = " "),
          100 * some(1000L), 100 * some(5000L))
    }
  }
}
