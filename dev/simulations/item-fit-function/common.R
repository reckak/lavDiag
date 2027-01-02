# The finished item_fit(): cells, data and the analysis of one dataset. Sourced by the other scripts, from the
# repository root. Sourcing needs base R only; datasets need lavaan and lavDiag, the latter from the working tree.

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))    # fc_*(): the data of study 1

IFF_DIR <- file.path("dev", "simulations", "item-fit-function")
# Directory of the results: SIM_OUT (default "results"; fs_out_dir() checks the name) in the directory of the study, or in
# SIM_ROOT for trials outside the repository
iff_out_dir <- function() file.path(Sys.getenv("SIM_ROOT", IFF_DIR), basename(fs_out_dir()))

# Cells -------------------------------------------------------------------------------

# One row per cell. Part a: data of study 1; b: bins in which the model is nearly certain of the answer, with and without
# joining them; c: models that study 1 did not have; d: both references of "sum" at several N. `N`: cases, of both groups
# together; `n`: datasets (per condition). The row number enters the seeds of b to d: append, never insert or reorder.
iff_cells <- function() {
  cells <- function(part, model, N, n) {
    g <- expand.grid(model = model, N = N, stringsAsFactors = FALSE)
    data.frame(id = paste0(part, "_", g$model, "_N", g$N), part = part, g, n = n)
  }
  study <- c("A_one06_ord2v_N200", "A_one12_ord2v_N1000", "A_one12_ord3v_N200", "A_three12_ord5v_N1000",
             "C_one06_ord2v_N200", "C_one12_ord2v_N500", "C_one04_ord3v_N500", "C_one06_cont_N500")
  rbind(
    data.frame(id = paste0("a_", study), part = "a", model = study, N = as.integer(sub(".*_N", "", study)),
               n = rep(c(1000L, 100L), each = 4L)),
    cells("b", c("steep2", "long2", "rare2", "rare5", "steep5"), c(300L, 1000L), 500L),
    cells("b", c("steep2", "long2"), 5000L, 200L),
    cells("b", c("slip_steep2", "slip_long2"), c(300L, 1000L), 200L),
    cells("c", c("groups_free", "groups_equal_cont", "groups_equal_ord", "mixed", "three9_cont", "three9_ord", "mcar_cont",
                 "mar_cont", "mar_ord", "second_order", "error_cov", "equal_loadings"), c(300L, 1000L), 400L),
    cells("c", paste0(rep(c("curve_g1", "intercept_g2", "loading_g2"), each = 2L), c("_cont", "_ord")), 1000L, 300L),
    cells("d", c("steep2", "long2"), c(200L, 300L, 500L, 1000L), 500L)
  )
}
iff_cell <- function(id) {
  cells <- iff_cells()
  row   <- which(cells$id == id)
  if (length(row) != 1L) stop("There is no cell '", id, "'; SIM_PLAN=table with chunk_plan.R lists them.", call. = FALSE)
  cbind(cells[row, ], row = row)
}
# Conditions of a cell: those of study 1, otherwise one. `bad`: number of the misfitting item, NA without one
iff_conds <- function(cell) {
  if (cell$part != "a") {
    return(data.frame(cond = "all", bad = if (grepl("^slip|_g[12]_", cell$model)) 3L else NA_integer_))
  }
  study <- fc_cells()
  study <- study[study$id == cell$model, ]
  k     <- fc_conds(study, cell$n)
  data.frame(cond = k$cond, bad = vapply(seq_len(nrow(k)), function(i) c(fc_misfits(study$type, k[i, ])$item, NA)[1L], 1L))
}

# Data and fits -----------------------------------------------------------------------

IFF_LOADINGS <- c(0.7, 0.5, 0.8, 0.6, 0.65, 0.55)
IFF_LOADINGS_9 <- c(0.7, 0.5, 0.8, 0.6, 0.7, 0.75, 0.5, 0.8, 0.65)
IFF_FIVE <- stats::qnorm(c(0.1, 0.3, 0.7, 0.9))    # thresholds of five categories
IFF_SHIFT <- c(-0.5, 0, 0.5)                       # of the thresholds of items 1, 2, 3, 4, ...
iff_syntax <- function(J) paste("f =~", paste0("y", seq_len(J), collapse = " + "))
IFF_THREE <- "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6\nf3 =~ y7 + y8 + y9"

# Ordinal answers 1, 2, ... to items of one factor x, with one vector of thresholds per item. `slip`: share of the cases that
# fail item 3 whatever their x is
iff_ordinal <- function(x, loadings, tau, slip = 0) {
  N <- length(x)
  y <- vapply(seq_along(loadings), function(j) {
    findInterval(loadings[j] * x + sqrt(1 - loadings[j]^2) * stats::rnorm(N), tau[[j]]) + 1
  }, x)
  if (slip > 0) y[stats::runif(N) < slip, 3L] <- 1
  colnames(y) <- paste0("y", seq_along(loadings))
  as.data.frame(y)
}
# Continuous items of one or several factors with the correlation matrix R; the items `ordinal` get five categories
iff_items <- function(N, loadings, factor, R = diag(1), ordinal = integer(), mean = 0, sd = 1, error = NULL) {
  J <- length(loadings)
  x <- matrix(stats::rnorm(N * max(factor)), N) %*% chol(R) * sd + mean
  e <- matrix(stats::rnorm(N * J), N)
  if (!is.null(error)) e <- e %*% chol(error)
  y <- x[, factor, drop = FALSE] * rep(loadings, each = N) + e * rep(sqrt(1 - loadings^2), each = N)
  for (j in ordinal) y[, j] <- findInterval(y[, j], IFF_FIVE + IFF_SHIFT[(j - 1L) %% 3L + 1L]) + 1
  colnames(y) <- paste0("y", seq_len(J))
  as.data.frame(y)
}
iff_two_groups <- function(N, ordinal = integer()) {
  one <- function(g, mean, sd) cbind(iff_items(N / 2, IFF_LOADINGS, rep(1L, 6L), ordinal = ordinal, mean = mean, sd = sd), g = g)
  rbind(one("a", 0, 1), one("b", 0.3, 1.2))
}
# Two groups of N / 2 whose item 3 differs: curved in group 1, or another intercept or loading in group 2
iff_group_misfit <- function(kind, ordinal) {
  N <- 500L
  do.call(rbind, lapply(1:2, function(g) {
    x <- stats::rnorm(N, if (g == 2) 0.3 else 0, if (g == 2) 1.2 else 1)
    s <- outer(x, IFF_LOADINGS)
    if (kind == "curve_g1" && g == 1)     s[, 3L] <- 0.8 * (sqrt(0.94) * x + sqrt(0.06) * (x^2 - 1) / sqrt(2))
    if (kind == "intercept_g2" && g == 2) s[, 3L] <- s[, 3L] + 0.25
    if (kind == "loading_g2" && g == 2)   s[, 3L] <- 0.5 * x
    y <- s + matrix(stats::rnorm(N * 6L), N) * rep(sqrt(1 - IFF_LOADINGS^2), each = N)
    if (ordinal) for (j in 1:6) y[, j] <- findInterval(y[, j], IFF_FIVE + IFF_SHIFT[(j - 1L) %% 3L + 1L]) + 1
    colnames(y) <- paste0("y", 1:6)
    data.frame(y, g = c("a", "b")[g])
  }))
}
# 25% of the answers missing completely at random, or at random: more often if the first item, which is complete, is high
iff_mcar <- function(d) {
  d[matrix(stats::runif(nrow(d) * ncol(d)) < 0.25, nrow(d))] <- NA
  d
}
iff_mar <- function(d) {
  z <- drop(scale(d$y1 + stats::rnorm(nrow(d))))
  for (j in 2:ncol(d)) d[stats::runif(nrow(d)) < stats::plogis(stats::qlogis(0.25) + 1.2 * z), j] <- NA
  d
}

# Draws the data of a cell of part b, c or d and fits its model, as a user would. An ordinal item whose rarest category does
# not occur is fitted with the other categories; in two groups, lavaan stops if a category is empty in one of them
iff_fit <- function(model, N) {
  cfa    <- function(syntax, d, ...) suppressWarnings(lavaan::cfa(syntax, d, ...))
  binary <- function(loadings, r, slip = 0) {
    J <- length(loadings)
    d <- iff_ordinal(stats::rnorm(N), loadings, as.list(seq(-r, r, length.out = J)), slip)
    cfa(iff_syntax(J), d, ordered = TRUE)
  }
  skewed <- function(loadings, tau) {
    J <- length(loadings)
    d <- iff_ordinal(stats::rnorm(N), loadings, lapply(seq_len(J), function(j) tau + c(-0.3, 0, 0.3)[(j - 1L) %% 3L + 1L]))
    cfa(iff_syntax(J), d, ordered = TRUE)
  }
  one   <- rep(1L, 6L)
  three <- rep(1:3, each = 3L)
  R     <- matrix(0.5, 3L, 3L) + diag(0.5, 3L)
  equal <- function(d, ordinal) {
    if (!ordinal) return(cfa(iff_syntax(6L), d, group = "g", group.equal = c("loadings", "intercepts"), meanstructure = TRUE))
    cfa(iff_syntax(6L), d, group = "g", group.equal = c("thresholds", "loadings", "intercepts"), ordered = paste0("y", 1:6))
  }
  if (grepl("_g[12]_", model)) {
    ordinal <- endsWith(model, "_ord")
    return(equal(iff_group_misfit(sub("_(cont|ord)$", "", model), ordinal), ordinal))
  }
  switch(
    model,
    steep2      = binary(rep(0.9, 10L), 1.5),
    long2       = binary(rep(c(0.7, 0.8), 12L), 2),
    slip_steep2 = binary(rep(0.9, 10L), 1.5, slip = 0.05),
    slip_long2  = binary(rep(c(0.7, 0.8), 12L), 2, slip = 0.05),
    rare2       = skewed(IFF_LOADINGS, stats::qnorm(0.95)),
    rare5       = skewed(IFF_LOADINGS, stats::qnorm(c(0.65, 0.82, 0.92, 0.975))),
    steep5      = skewed(rep(0.9, 8L), IFF_FIVE),
    groups_free       = cfa(iff_syntax(6L), iff_two_groups(N), group = "g", meanstructure = TRUE),
    groups_equal_cont = equal(iff_two_groups(N), FALSE),
    groups_equal_ord  = equal(iff_two_groups(N, 1:6), TRUE),
    mixed             = cfa(iff_syntax(6L), iff_items(N, IFF_LOADINGS, one, ordinal = c(2L, 4L, 6L)), ordered = c("y2", "y4", "y6")),
    three9_cont       = cfa(IFF_THREE, iff_items(N, IFF_LOADINGS_9, three, R), meanstructure = TRUE),
    three9_ord        = cfa(IFF_THREE, iff_items(N, IFF_LOADINGS_9, three, R, ordinal = 1:9), ordered = TRUE,
                            parameterization = "theta"),
    mcar_cont         = cfa(iff_syntax(6L), iff_mcar(iff_items(N, IFF_LOADINGS, one)), missing = "ml"),
    mar_cont          = cfa(iff_syntax(6L), iff_mar(iff_items(N, IFF_LOADINGS, one)), missing = "ml"),
    mar_ord           = cfa(iff_syntax(6L), iff_mar(iff_items(N, IFF_LOADINGS, one, ordinal = 1:6)), ordered = TRUE,
                            missing = "pairwise"),
    second_order      = {
      h <- stats::rnorm(N)
      x <- 0.8 * h + 0.6 * matrix(stats::rnorm(N * 3L), N)
      y <- x[, three] * rep(IFF_LOADINGS_9, each = N) +
        matrix(stats::rnorm(N * 9L), N) * rep(sqrt(1 - IFF_LOADINGS_9^2), each = N)
      colnames(y) <- paste0("y", 1:9)
      cfa(paste(IFF_THREE, "\nh =~ f1 + f2 + f3"), as.data.frame(y), meanstructure = TRUE)
    },
    error_cov         = {
      E <- diag(9L)
      E[1L, 4L] <- E[4L, 1L] <- 0.4
      cfa(paste(IFF_THREE, "\ny1 ~~ y4"), iff_items(N, IFF_LOADINGS_9, three, R, error = E), meanstructure = TRUE)
    },
    equal_loadings    = cfa("f =~ a * y1 + a * y2 + a * y3 + a * y4 + a * y5 + a * y6", iff_items(N, rep(0.65, 6L), one),
                            meanstructure = TRUE, std.lv = TRUE),
    stop("No model '", model, "'.", call. = FALSE)
  )
}

# One dataset -------------------------------------------------------------------------

# Evaluates `expr` with other values of constants of lavDiag; `constants` is a named list
iff_with <- function(constants, expr) {
  if (!length(constants)) return(expr)
  put <- function(x) for (name in names(x)) utils::assignInNamespace(name, x[[name]], "lavDiag")
  old <- mget(names(constants), asNamespace("lavDiag"))
  on.exit(put(old))
  put(constants)
  expr
}
# Variants of item_fit(): `joined` = FALSE: bins in which the model is nearly certain of the answer stay as they are;
# `reference`: the one of "sum" whatever N is
IFF_VARIANTS <- list(
  default    = list(),
  not_joined = list(.item_fit_min_observed = 0, .item_fit_min_simulated = 0),
  drawn      = list(.item_fit_max_drawn = Inf),
  normal     = list(.item_fit_max_drawn = 0)
)

# Result of item_fit() for one test and variant, one row per item and group. `reference`: "drawn" (sums of drawn cases) or
# "normal" (draws), as item_fit() used it; `skewed`: whether it warns about a skewed latent variable
iff_test <- function(fit, test, variant, seed) {
  sec <- system.time(
    r <- iff_with(IFF_VARIANTS[[variant]], suppressWarnings(lavDiag::item_fit(fit, test = test, seed = seed, verbose = FALSE)))
  )[["elapsed"]]
  if (any(r$test != test)) stop("item_fit() did not use the test ", test)
  n_ref <- attr(r, "lavdiag_item_fit_meta")$n_ref[r$.gid]
  data.frame(gid = r$.gid, item = stats::ave(r$.gid, r$.gid, FUN = seq_along), test = test, joined = variant != "not_joined",
             reference = ifelse(n_ref < 9999, "drawn", "normal"), p = r$p_value, p_adjusted = r$p_adjusted, n_bins = r$n_bins,
             skewed = any(attr(r, "lavdiag_item_fit_skewness")$p_adjusted < 0.05, na.rm = TRUE), sec = sec)
}
# All tests and variants of a part
iff_tests <- function(fit, part, seed) {
  if (part == "d") return(rbind(iff_test(fit, "sum", "drawn", seed), iff_test(fit, "sum", "normal", seed)))
  runs <- expand.grid(test = c("sum", "max"), variant = c("default", if (part == "b") "not_joined"), stringsAsFactors = FALSE)
  do.call(rbind, Map(iff_test, list(fit), runs$test, runs$variant, seed))
}

# Short name of the reason why a dataset cannot be analysed. lavaan's message about an empty category has the counts
iff_reason <- function(message) {
  if (grepl("some categories of variable", message, fixed = TRUE)) return("empty category")
  substr(trimws(gsub("[[:space:]]+", " ", message)), 1L, 100L)
}

#' One dataset: draw, fit, tests
#'
#' @return List: `cond`, `dataset`, `status` ("ok" or the reason why it was not analysed) and, if "ok", `items`, the rows of
#'   iff_tests().
iff_dataset <- function(cell, cond, dataset) {
  res <- tryCatch({
    if (cell$part == "a") {
      study <- fc_cells()
      study <- study[study$id == cell$model, ]
      k     <- fc_conditions(study$part)
      k     <- k[k$cond == cond, ]
      set.seed(fc_seed(study, k$index, dataset), "Mersenne-Twister", "Inversion", "Rejection")
      y     <- fc_generate(study, k)
      f     <- fc_fit(y, study)$status                   # the rules of the study for datasets that are not used
      if (f != "ok") stop(f)
      fit   <- suppressWarnings(fc_cfa(y, study, lean = FALSE))
    } else {
      set.seed(500000000L + 1000000L * cell$row + dataset, "Mersenne-Twister", "Inversion", "Rejection")
      fit <- iff_fit(cell$model, cell$N)
      if (!lavaan::lavInspect(fit, "converged")) stop("not converged")
      if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) stop("improper solution")
    }
    # The seed of item_fit() is the number of the dataset, far from those of the data
    list(status = "ok", items = iff_tests(fit, cell$part, seed = dataset))
  }, error = function(e) list(status = iff_reason(conditionMessage(e))))
  c(list(cond = cond, dataset = dataset), res)
}
