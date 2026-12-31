# How extreme the factor scores of a person are, for person_fit_plot(type = "scatter"): share of the persons who
# follow the model with a p-value up to .05 (and .01).
#
#   Rscript dev/simulations/person-fit-function/extreme_scores.R > dev/simulations/person-fit-function/extreme_scores.log
#
# About 20 minutes. One section only, or some of its cases, so that several can run at the same time (the stored log is put
# together from six such runs):
#   Rscript dev/simulations/person-fit-function/extreme_scores.R <1 or 2> [<names in `scales` (1) or `cells` (2)>]
#
# 1. Two definitions if answers are missing. Known parameters; 20,000 persons are compared with 20,000 others, all from the
# model, with answers missing completely at random. The scores are the posterior means of the factors.
#   own items  distance of the scores with the covariance matrix that scores from the answered items of the person have;
#              persons with other missing answers are made comparable by the chi-square distribution (person_fit())
#   all alike  distance with the mean and the covariance matrix of the scores of all simulated persons
# With complete answers the two differ little: the last column has the share of the persons with another decision at .05.
#
# 2. person_fit() as it is used: 20 datasets of 1000 persons per cell, the model fitted to each of them, 20,000 simulated
# persons. The models and persons are those of the study (common.R), and four further cells with continuous items.
# The standard error of a rate is about .0015 (overall).

source(file.path("dev", "simulations", "person-fit-function", "common.R"))
invisible(fp_load())
args  <- commandArgs(TRUE)
wants <- function(section) !length(args) || args[1L] == section
cases <- function(all) if (length(args) > 1L) intersect(args[-1L], all) else all
say   <- function(...) cat(sub(" +\n$", "\n", sprintf(...)), sep = "")            # no blanks at the end of a line
rate  <- function(x) sub("^0", "", sprintf("%.3f", x))
options(width = 130)

# 1 ---------------------------------------------------------------------------------------

simple <- function(q, per, cuts, r = 0.3, cont = integer(), shift = c(-0.5, 0, 0.5)) {
  p <- q * per
  L <- matrix(0, p, q, dimnames = list(NULL, paste0("f", seq_len(q))))
  L[cbind(seq_len(p), rep(seq_len(q), each = per))] <- seq(0.5, 0.8, length.out = per)
  tau <- lapply(rep_len(shift, p), function(s) cuts + s)
  tau[cont] <- list(NULL)
  list(L = L, nu = rep(0, p), Theta = diag(1 - rowSums(L^2)), tau = tau, ord = !(seq_len(p) %in% cont),
       alpha = rep(0, q), Phi = diag(q) * (1 - r) + r)
}
five   <- stats::qnorm(c(0.1, 0.3, 0.7, 0.9))
scales <- list(
  "one factor, 9 items, 5 categories"      = simple(1L, 9L, five),
  "one factor, 9 items, 2 categories"      = simple(1L, 9L, 0),
  "three factors, 12 items, 5 categories"  = simple(3L, 4L, five),
  "three factors, 12 items, 3 categories"  = simple(3L, 4L, stats::qnorm(c(0.3, 0.7))),
  "three factors, 12 items, 2 categories"  = simple(3L, 4L, 0),
  "three factors, 12 items, 5 skewed cat." = simple(3L, 4L, stats::qnorm(c(0.4, 0.7, 0.85, 0.95))),
  "three factors, 12 items, mixed"         = simple(3L, 4L, five, cont = seq(1L, 11L, 2L)),
  "five factors, 15 items, 5 categories"   = simple(5L, 3L, five)
)

one_scale <- function(par, missing, n = 20000L) {
  persons <- function() {
    y <- .item_fit_simulate(list(par), list(matrix(0, n, nrow(par$L))))[[1L]]
    y[matrix(stats::runif(length(y)) < missing, n)] <- NA
    y[.person_fit_answered_df(y, par$L) > 0L, , drop = FALSE]
  }
  own  <- persons()
  y    <- rbind(own, persons())
  mod  <- .person_fit_model(par)
  s    <- .person_fit_distance(y, mod)$scores
  i    <- seq_len(nrow(own))
  ex   <- .person_fit_extreme(y, mod, s)
  as_p <- function(value) .person_fit_p(value[i], value[-i])
  p <- list(
    "own items" = as_p(-stats::pchisq(ex$d2, ex$df, lower.tail = FALSE, log.p = TRUE)),
    "all alike" = as_p(stats::mahalanobis(s, colMeans(s[-i, , drop = FALSE]), stats::cov(s[-i, , drop = FALSE])))
  )
  gone <- factor(pmin(rowSums(is.na(own)), 5L), 0:5)
  list(n = tabulate(gone, 6L), other = mean((p[[1L]] <= 0.05) != (p[[2L]] <= 0.05)),
       rates = lapply(p, function(p) c(mean(p <= 0.05), mean(p <= 0.01), tapply(p <= 0.05, gone, mean))))
}

if (wants("1")) {
  if (!length(args) || length(args) == 1L || identical(args[2L], names(scales)[1L])) {
    say("%s, lavaan %s\n\n", R.version.string, format(utils::packageVersion("lavaan")))
    say("1. Persons who follow the model with extreme scores, by the number of missing answers. Known parameters\n\n")
    say("%-40s %-8s %-10s | %5s %5s | %5s %5s %5s %5s %5s %5s | %s\n", "scale", "missing", "definition", "p.05", "p.01",
        "0", "1", "2", "3", "4", "5+", "other decision")
  }
  for (name in cases(names(scales))) for (missing in c(0, 0.1, 0.3)) {
    set.seed(1)
    x <- one_scale(scales[[name]], missing)
    for (what in names(x$rates)) {
      r <- x$rates[[what]]
      # Groups of less than 200 persons say nothing about a rate of .05
      by <- ifelse(x$n < 200, "-", rate(r[3:8]))
      say("%-40s %-8s %-10s | %5s %5s | %5s %5s %5s %5s %5s %5s | %s\n", name, sprintf("%.0f%%", 100 * missing), what, rate(r[1L]),
          rate(r[2L]), by[1L], by[2L], by[3L], by[4L], by[5L], by[6L], if (what == "all alike" && !missing) rate(x$other) else "")
    }
  }
}

# 2 ---------------------------------------------------------------------------------------

grid  <- fp_cells()
grid  <- grid[grid$share == 0, ]
extra <- function(id, model, missing) {
  row <- grid[grid$id == "c08_one12_mixed_mcar15", ]
  row[c("id", "model", "type", "missing")] <- list(id, model, "cont", missing)
  row
}
grid <- rbind(grid, extra("x1_one12_cont", "one12", "none"), extra("x2_three12_cont", "three12", "none"),
              extra("x3_three12_cont_mcar15", "three12", "mcar15"), extra("x4_three12_cont_mcar30", "three12", "mcar30"))
cells <- stats::setNames(split(grid, seq_len(nrow(grid))), grid$id)

if (wants("2")) {
  if (!length(args) || length(args) == 1L || identical(args[2L], names(cells)[1L])) {
    say("\n2. The same with estimated parameters: 20 datasets of 1000 persons per cell, person_fit(n_sim = 20000)\n\n")
    say("%-28s | %5s %5s | %5s %5s %5s | %5s %5s | %s\n", "cell", "p.05", "p.01", "0", "1-2", "3+", "gr. 1", "gr. 2",
        "datasets, both p-values <= .05")
  }
  for (name in cases(names(cells))) {
    cell <- cells[[name]]
    sets <- lapply(seq_len(20L), function(dataset) {
      data <- fp_sample(cell, dataset)
      fit  <- fp_fit(data$y, cell)
      if (is.null(fit$fit)) return(NULL)
      res  <- person_fit(fit$fit, n_sim = 20000L, seed = dataset, plan = "sequential", verbose = FALSE)
      m    <- attr(res, "lavdiag_person_fit_model")
      p    <- unlist(lapply(m$extreme, `[[`, "p"))[match(res$.rid, unlist(m$rid))]
      data.frame(p = p, answers = res$p_value, group = res$.gid,
                 gone = findInterval(rowSums(is.na(data$y[grep("^y", names(data$y))]))[res$.rid], c(1, 3)))
    })
    x  <- do.call(rbind, sets)
    x  <- x[!is.na(x$p), ]
    by <- function(which) if (sum(which) < 200) "-" else rate(mean(x$p[which] <= 0.05))
    gaps <- cell$missing != "none"
    two  <- max(x$group) > 1L
    say("%-28s | %5s %5s | %5s %5s %5s | %5s %5s | %d, %s\n", name, rate(mean(x$p <= 0.05)), rate(mean(x$p <= 0.01)),
        if (gaps) by(x$gone == 0L) else "", if (gaps) by(x$gone == 1L) else "", if (gaps) by(x$gone == 2L) else "",
        if (two) by(x$group == 1L) else "", if (two) by(x$group == 2L) else "",
        sum(lengths(sets) > 0L), sub("^0", "", sprintf("%.4f", mean(x$p <= 0.05 & x$answers <= 0.05))))
  }
}
