# Seconds of the whole person_fit() with its defaults (100,000 simulated persons), and what workers and the smaller
# number of simulated persons in the rounds of fitting again save (README.md). Workers load the installed lavDiag, so the
# version under study has to be installed, into a library of its own:
#   mkdir <library>; R CMD INSTALL --library=<library> .
#   Rscript dev/simulations/person-fit-function/timing.R <library> > dev/simulations/person-fit-function/timing.log
# About 6 minutes. Models or cases only, so that the run can be divided:
#   Rscript dev/simulations/person-fit-function/timing.R <library> <models, e.g. 1,2> <cases, e.g. one,refit>
# Stops if lavDiag is not loaded from this library or if its code for person_fit() is not that of the working tree.
# Every case runs twice, the shorter time counts. The times of four workers include their start and end.

args <- commandArgs(TRUE)
if (!length(args) || !dir.exists(args[1L])) stop("The first argument must be the library with lavDiag.", call. = FALSE)
library_path <- normalizePath(args[1L], "/")
.libPaths(c(library_path, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
chosen <- function(i, all) if (length(args) >= i) intersect(strsplit(args[i], ",")[[1L]], all) else all

# This process and the workers
found <- c(getNamespaceInfo(asNamespace("lavDiag"), "path"), local({
  cl <- parallelly::makeClusterPSOCK(1L)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function() getNamespaceInfo(loadNamespace("lavDiag"), "path"))[[1L]]
}))
if (any(tolower(dirname(normalizePath(found, "/"))) != tolower(library_path))) {
  stop("lavDiag was not loaded from the library given as the first argument.", call. = FALSE)
}
ns   <- asNamespace("lavDiag")
code <- new.env(parent = ns)
for (f in c("person_fit.R", "person_fit_distance.R", "person_fit_helpers.R", "item_fit_helpers.R")) {
  sys.source(file.path("R", f), code, keep.source = FALSE)
}
same <- vapply(ls(code, all.names = TRUE), function(x) identical(deparse(get(x, code)), deparse(get(x, ns))), NA)
if (!all(same)) stop("The installed lavDiag has other code: ", toString(names(same)[!same]), ".", call. = FALSE)

# Replace an object of the package while `expr` is computed; for this process only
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

MODELS <- list(`1` = c(factors = 3L, per = 4L), `2` = c(factors = 5L, per = 5L))
CASES  <- c("one", "refit", "refit_all")

# Five categories, loadings from .5 to .8, factor correlations of .3; 1000 persons, the first 200 answer at random
draw <- function(q, per) {
  p <- q * per
  n <- 1000L
  L <- matrix(0, p, q)
  L[cbind(seq_len(p), rep(seq_len(q), each = per))] <- seq(0.5, 0.8, length.out = per)
  cuts <- stats::qnorm(c(0.1, 0.3, 0.7, 0.9))
  y <- matrix(stats::rnorm(n * q), n) %*% chol(diag(q) * 0.7 + 0.3) %*% t(L) +
    matrix(stats::rnorm(n * p), n) * rep(sqrt(1 - rowSums(L^2)), each = n)
  for (j in seq_len(p)) y[, j] <- findInterval(y[, j], cuts + c(-0.5, 0, 0.5)[(j - 1L) %% 3L + 1L]) + 1
  y[1:200, ] <- sample.int(5L, 200L * p, replace = TRUE)
  colnames(y) <- paste0("y", seq_len(p))
  syntax <- paste0("f", seq_len(q), " =~ ",
                   vapply(seq_len(q), function(k) paste0("y", per * (k - 1L) + seq_len(per), collapse = " + "), ""))
  lavaan::cfa(paste(syntax, collapse = "\n"), as.data.frame(y), ordered = TRUE, std.lv = TRUE, estimator = "DWLS",
              se = "none", test = "none")
}
# list(sec, value, inside): the shorter time of two runs, the result, and the seconds in .person_fit_distance()
run <- function(fit, workers = 1L, refit = FALSE) {
  inside   <- 0
  distance <- ns$.person_fit_distance
  timed    <- function(...) {
    t0 <- proc.time()[["elapsed"]]
    on.exit(inside <<- inside + proc.time()[["elapsed"]] - t0)
    distance(...)
  }
  once <- function() {
    inside <<- 0
    sec <- system.time(value <- with_value(".person_fit_distance", timed, lavDiag::person_fit(
      fit, refit = refit, seed = 1, verbose = FALSE, plan = if (workers > 1L) "multisession" else "sequential",
      workers = if (workers > 1L) workers
    )))[["elapsed"]]
    list(sec = sec, value = value, inside = inside)
  }
  both <- list(once(), once())
  stopifnot(identical(both[[1L]]$value, both[[2L]]$value))
  both[[which.min(c(both[[1L]]$sec, both[[2L]]$sec))]]
}
say <- function(...) cat(sprintf(...), sep = "")
same_as <- function(a, b) if (identical(a$value, b$value)) "identical" else "DIFFERENT"
rounds  <- function(x) nrow(attr(x$value, "lavdiag_person_fit_meta")$rounds)

if (length(args) < 3L || (chosen(2L, names(MODELS))[1L] == "1" && chosen(3L, CASES)[1L] == "one")) {
  say("lavDiag %s, lavaan %s, mgcv %s - %s, %d cores for R\n", format(utils::packageVersion("lavDiag")),
      format(utils::packageVersion("lavaan")), format(utils::packageVersion("mgcv")), R.version.string,
      as.integer(parallelly::availableCores()))
  cat("Run on a busy computer (6 cores, about 80% load by other programs): on a free one the times are shorter, and\n",
      "workers probably save more. Shorter time of two runs; 1000 persons, 100,000 simulated ones; four workers with their start\n", sep = "")
}
for (m in chosen(2L, names(MODELS))) {
  size <- MODELS[[m]]
  set.seed(1)
  fit  <- draw(size[["factors"]], size[["per"]])
  info <- lavDiag::model_info(fit)
  data <- ns$.item_fit_data(fit, info)
  par  <- ns$.person_fit_params(fit, info, data)
  auto <- function(refit) ns$.person_fit_workers(par, data, 100000L, refit)
  for (case in chosen(3L, CASES)) {
    say("\n%d items, %d factors, ", prod(size), size[["factors"]])
    if (case == "one") {
      a <- run(fit)
      b <- run(fit, 4L)
      say("one fit\n   one process %.1f s, of which %.0f%% in .person_fit_distance(); four workers %.1f s, results %s\n", a$sec,
          100 * a$inside / a$sec, b$sec, same_as(a, b))
      say("   plan = \"auto\" uses %d process(es) here\n", auto(FALSE))
    } else if (case == "refit") {
      a <- run(fit, refit = TRUE)
      b <- run(fit, 4L, refit = TRUE)
      say("refit = TRUE\n   one process %.1f s, %d rounds; four workers %.1f s, results %s\n", a$sec, rounds(a), b$sec, same_as(a, b))
      say("   plan = \"auto\" uses %d process(es) here\n", auto(TRUE))
    } else {
      setting <- utils::modifyList(ns$.person_fit_refit, list(n_sim = 100000L))
      a <- with_value(".person_fit_refit", setting, run(fit, refit = TRUE))
      say("refit = TRUE with 100,000 instead of 20,000 simulated persons in every round\n   one process %.1f s, %d rounds\n",
          a$sec, rounds(a))
    }
  }
}
