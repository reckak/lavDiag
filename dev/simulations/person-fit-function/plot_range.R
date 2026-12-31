# Range of the expected answers in person_fit_plot(type = "detail"): share of the answers of ordinal items that are
# outside the 95% range, i.e. of filled points, with three definitions of the range.
#
#   Rscript dev/simulations/person-fit-function/plot_range.R > dev/simulations/person-fit-function/plot_range.log
#
# About two minutes. One section only: `Rscript dev/simulations/person-fit-function/plot_range.R <1 or 2>`.
#
# Definitions, for the probabilities of the categories given the other answers of the person (.person_fit_expected()):
#   narrowest the narrowest run of neighboring categories with a probability of at least .95 (default of the function)
#   central   from the first category with a cumulative probability above .025 to the first one with at least .975
#             (`range = "central"`)
#   set       the smallest set of the most probable categories with at least .95, neighbors or not (not in the function)
#
# 1. One factor, 12 items with loadings from .5 to .8, known parameters. The thresholds of three successive items are shifted
# by -.5, 0 and .5; the percentages of the categories are those without a shift. 250 persons who follow the model and 250
# who answer at random (all categories equally probable, whatever the item).
#
# The range of an answer does not depend on this answer. The share is therefore not counted but computed from the ranges,
# which is more exact: the mean over all persons and items of the probability outside the range, under the model for
# persons who follow it, and 1 / (number of categories) per category for random answers.
#
# Continuous items, for comparison: answers of 5000 persons, counted. Random answers are normal with the mean and SD of the
# item, but independent of each other.
#
# 2. An example: HolzingerSwineford1939, x1 to x9 cut into five categories of equal width, three factors. All persons, with
# the probabilities that the plot shows for `type = "detail"`.

pkgload::load_all(".", quiet = TRUE)
options(width = 120)
N      <- 250L
LEVEL  <- 0.95
wants  <- function(section) !length(commandArgs(TRUE)) || commandArgs(TRUE)[1L] == section
load   <- seq(0.5, 0.8, length.out = 12L)
scales <- list(
  "2: 50/50" = c(50, 50), "2: 80/20" = c(80, 20), "3: 33/33/33" = rep(1, 3), "3: 60/30/10" = c(60, 30, 10),
  "4: 25/25/25/25" = rep(25, 4), "5: 20/20/20/20/20" = rep(20, 5), "5: 10/20/40/20/10" = c(10, 20, 40, 20, 10),
  "5: 5/15/25/35/20" = c(5, 15, 25, 35, 20), "5: 40/30/15/10/5" = c(40, 30, 15, 10, 5),
  "5: 20/28/4/28/20" = c(20, 28, 4, 28, 20), "7: equal" = rep(1, 7)
)

# Is a category outside? For the probabilities `p`, one definition per column
outside <- function(p) {
  k     <- seq_along(p)
  out   <- function(rule) {
    range <- .person_fit_range(list(p = p), LEVEL, rule)
    k < range[1L] | k > range[2L]
  }
  order <- order(-p)
  set   <- order[seq_len(which(cumsum(p[order]) / sum(p) >= LEVEL - 1e-12)[1L])]
  cbind(narrowest = out("narrowest"), central = out("central"), set = !(k %in% set))
}
model <- function(tau, ord) {
  list(L = matrix(load, dimnames = list(NULL, "f")), nu = rep(0, 12L), Theta = diag(1 - load^2), tau = tau,
       ord = rep(ord, 12L), alpha = 0, Phi = matrix(1))
}
follow <- function(par, n) .item_fit_simulate(list(par), list(matrix(0, n, 12L)))[[1L]]
# Mean over persons and items; `weight`: probabilities of the categories of an answer
share <- function(y, par, weight) {
  100 * rowMeans(vapply(.person_fit_expected(y, par), function(d) colSums(outside(d$p) * weight(d$p)), numeric(3L)))
}

if (wants("1")) {
  cat(R.version.string, "\n\n", sep = "")
  cat("1. Answers outside the 95% range (%). One factor, 12 items\n\n")
  cat(sprintf("%-20s | %-26s | %-26s\n", "categories", "persons who follow the model", "random answers"))
  cat(sprintf("%-20s | %10s %8s %8s | %10s %8s %8s\n", "", "narrowest", "central", "set", "narrowest", "central", "set"))
  for (name in names(scales)) {
    s    <- scales[[name]]
    cuts <- stats::qnorm(utils::head(cumsum(s) / sum(s), -1L))
    par  <- model(lapply(rep_len(c(-0.5, 0, 0.5), 12L), function(shift) cuts + shift), TRUE)
    set.seed(1)
    a <- share(follow(par, N), par, function(p) p / sum(p))
    b <- share(matrix(sample.int(length(s), N * 12L, replace = TRUE), N), par, function(p) rep(1 / length(p), length(p)))
    cat(sprintf("%-20s | %10.2f %8.2f %8.2f | %10.1f %8.1f %8.1f\n", name, a[1L], a[2L], a[3L], b[1L], b[2L], b[3L]))
  }

  par <- model(vector("list", 12L), FALSE)
  count <- function(y) {
    range <- vapply(.person_fit_expected(y, par), .person_fit_range, numeric(2L), level = LEVEL)
    100 * mean(y < range[1L, ] | y > range[2L, ])
  }
  set.seed(1)
  cat(sprintf("%-20s | %28.2f | %28.1f\n", "continuous", count(follow(par, 5000L)),
              count(matrix(stats::rnorm(5000L * 12L), 5000L))))
}

if (wants("2")) {
  items <- paste0("x", 1:9)
  data  <- as.data.frame(lapply(lavaan::HolzingerSwineford1939[items], cut, breaks = 5, labels = FALSE))
  fit   <- lavaan::cfa("visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6\n speed =~ x7 + x8 + x9", data, ordered = TRUE)
  res   <- person_fit(fit, seed = 1, plan = "none", verbose = FALSE)
  known <- attr(res, "lavdiag_person_fit_model")
  y     <- known$data[[1L]]
  stopifnot(identical(res$.rid, seq_len(nrow(y))), !anyNA(y))
  p     <- lapply(.person_fit_expected(y, known$par[[1L]]), `[[`, "p")
  own   <- matrix(vapply(seq_along(p), function(i) p[[i]][y[i]], 0), nrow(y))
  low   <- res$p_value <= 0.05

  cat("\n2. HolzingerSwineford1939, x1 to x9 in five categories of equal width, three factors, person_fit(fit, seed = 1)\n\n")
  marked <- list()
  for (rule in c("narrowest", "central")) {
    out <- vapply(seq_along(p), function(i) outside(p[[i]])[y[i], rule], NA)
    marked[[rule]] <- matrix(out, nrow(y))
    some <- rowSums(marked[[rule]]) > 0
    cat(sprintf("%-10s | persons with an answer outside the range: %2d of %d with p <= .05, %2d of %d others | %.2f%% of all answers\n",
                rule, sum(some[low]), sum(low), sum(some[!low]), sum(!low), 100 * mean(out)))
  }
  cat("\nPerson 254, p = ", format(round(res$p_value[254L], 3)), "\n", sep = "")
  cat(sprintf("%-32s | %s\n", "item", paste(sprintf("%5s", items), collapse = " ")))
  cat(sprintf("%-32s | %s\n", "answer", paste(sprintf("%5d", as.integer(y[254L, ])), collapse = " ")))
  cat(sprintf("%-32s | %s\n", "probability given the others", paste(sprintf("%5.3f", own[254L, ]), collapse = " ")))
  for (rule in names(marked)) {
    cat(sprintf("%-32s | %s\n", paste0("outside, ", rule), paste(sprintf("%5s", ifelse(marked[[rule]][254L, ], "yes", "-")), collapse = " ")))
  }
}
