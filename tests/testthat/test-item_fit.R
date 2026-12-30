# item_fit(): Q1 and RMSD of the binned residuals of an item, with a reference from
# datasets simulated from the fitted model and fitted again. The definitions are those of
# dev/simulations/item-fit-reference/binned_stat.R; if_hand_bins() computes the bins from the output
# of plausible_values() and augment(), one draw, group and item at a time.

.if_cache <- new.env()
if_fit <- function(nm) {
  if (is.null(.if_cache[[nm]])) {
    .if_cache[[nm]] <- switch(
      nm,
      cont     = .fit_hs_cont("visual =~ x1 + x2 + x3", meanstructure = TRUE),
      ord      = .fit_hs_ord("visual =~ x1 + x2 + x3", first = 0L),   # coded 0, 1, 2
      # x1, x2 ordinal, x3 continuous
      mixed_mg = .fit_hs_ord("visual =~ x1 + x2 + x3", ordinal = c("x1", "x2"), group = "school",
                             parameterization = "theta"),
      # five items of all types, 60 missing values each, pairwise
      miss     = .fit_mixed_rescov()
    )
  }
  .if_cache[[nm]]
}
# The arguments that most tests share
if_run <- function(fit, ...) item_fit(fit, ..., seed = 1, plan = "sequential", verbose = FALSE)

# Bins of the items of every group and draw, from a table of plausible values: the rows of the
# attribute `lavdiag_item_fit_bins`
if_hand_bins <- function(fit, pv, n_bins = 10) {
  info  <- model_info(fit)
  theta <- lapply(.pv_est_list(fit), function(e) diag(e$theta))
  one <- function(a, j) {
    r <- a[[paste0(".resid_", j)]]
    m <- a[[paste0(".yhat_", j)]]
    v <- rep(theta[[a$.gid[1]]][[j]], length(r))
    if (j %in% info$ov_ordinal) {
      sc <- info$ov_ordinal_scores[[j]]
      pr <- as.matrix(a[paste0(".pr_", make.names(sc), "__", j)])
      v  <- drop(pr %*% sc^2) - drop(pr %*% sc)^2
    }
    seen <- !is.na(r)
    bin  <- ceiling(n_bins * rank(m[seen], ties.method = "max") / sum(seen))
    bins <- split(data.frame(r, m, v)[seen, ], bin)
    data.frame(
      .gid = a$.gid[1], item = j, .draw = a$.draw[1], bin = as.integer(names(bins)),
      n        = vapply(bins, nrow, 0L),
      expected = vapply(bins, function(b) mean(b$m), 0),
      resid    = vapply(bins, function(b) mean(b$r), 0),
      se       = vapply(bins, function(b) sqrt(sum(b$v)) / nrow(b), 0),
      row.names = NULL
    )
  }
  per_draw <- lapply(split(pv, pv$.draw), function(p) {
    a <- augment(fit, data = p, info = info, ci = FALSE, se_yhat = FALSE, se_fs = FALSE)
    a$.draw <- p$.draw[1]
    do.call(rbind, lapply(split(a, a$.gid), function(a_g) {
      do.call(rbind, lapply(info$observed_variables, one, a = a_g))
    }))
  })
  b <- do.call(rbind, per_draw)
  b <- b[order(b$.gid, match(b$item, info$observed_variables), b$.draw, b$bin), ]
  tibble::as_tibble(b)
}

# Statistics of the table, from the bins
if_from_bins <- function(b) {
  unit <- paste(b$.gid, b$item)
  s <- vapply(split(b, factor(unit, unique(unit))), function(b) {
    draws <- split(b, b$.draw)
    c(n      = sum(draws[[1]]$n),
      n_bins = min(vapply(draws, nrow, 0L)),
      rmsd   = sqrt(mean(vapply(draws, function(d) sum(d$n * d$resid^2) / sum(d$n), 0))),
      q1     = mean(vapply(draws, function(d) sum((d$resid / d$se)^2), 0)))
  }, numeric(4))
  tibble::as_tibble(t(s))
}

# The bins equal those by hand, and the table follows from them
expect_hand <- function(res, fit, ...) {
  bins <- attr(res, "lavdiag_item_fit_bins")$observed
  expect_equal(bins, if_hand_bins(fit, plausible_values(fit, seed = 1), ...), tolerance = 1e-10)
  expect_equal(res[c("n", "n_bins", "rmsd", "q1")], if_from_bins(bins), tolerance = 1e-10,
               ignore_attr = TRUE)
}

test_that("RMSD and Q1 equal a computation by hand (continuous, ordinal)", {
  res <- if_run(if_fit("cont"), n_sim = 1)
  expect_hand(res, if_fit("cont"))
  expect_named(res, c(".gid", ".group", "item", "n", "n_bins", "rmsd", "q1", "p_value", "p_adjusted"))
  expect_identical(res$item, c("x1", "x2", "x3"))
  expect_identical(res$.group, rep(NA_character_, 3))
  expect_identical(res$n_bins, rep(10L, 3))

  expect_hand(if_run(if_fit("ord"), n_sim = 1, n_bins = 5), if_fit("ord"), n_bins = 5)
})

test_that("arguments and unsupported models give clear errors", {
  fit <- if_fit("cont")
  expect_error(item_fit(fit, n_bins = 1), "n_bins")
  expect_error(item_fit(fit, n_sim = 0), "n_sim")
  expect_error(item_fit(fit, n_draws = 1.5), "n_draws")
  expect_error(item_fit(fit, seed = "a"), "seed")
  expect_error(item_fit(fit, p_adjust = "none of these"), "arg")
  expect_error(item_fit(fit, plan = "cluster"), "cluster")

  d <- lavaan::HolzingerSwineford1939
  m <- "visual =~ x1 + x2 + x3"
  expect_error(item_fit(lavaan::cfa(m, d)), "meanstructure")
  expect_error(item_fit(lavaan::cfa(paste(m, "\n visual ~ ageyr"), d, meanstructure = TRUE)),
               "item_fit\\(\\) does not support models with exogenous observed covariates")
  d$w <- rep(1:7 / 4, 43)
  expect_error(item_fit(lavaan::cfa(m, d, sampling.weights = "w", meanstructure = TRUE)), "weights")
  fit_cl <- suppressWarnings(lavaan::cfa(m, d, cluster = "w", meanstructure = TRUE))   # few clusters
  expect_error(item_fit(fit_cl), "cluster")
  # The table of a sam() fit holds its estimates: a refit would return them for any data
  expect_error(item_fit(lavaan::sam(m, d, meanstructure = TRUE)), "sam")

  # Correlations .6, .6 and .3 need a squared loading of .6 * .6 / .3 = 1.2, i.e. a negative
  # residual variance of y1
  r <- matrix(c(1, .6, .6, .6, 1, .3, .6, .3, 1), 3)
  y <- withr::with_seed(1, matrix(stats::rnorm(900), 300) %*% chol(r))
  colnames(y) <- c("y1", "y2", "y3")
  fit <- suppressWarnings(lavaan::cfa("f =~ y1 + y2 + y3", as.data.frame(y), meanstructure = TRUE))
  expect_error(item_fit(fit), "not admissible")
  # A residual variance fixed at 0 passes lavaan's check, but leaves no plausible values
  fit <- lavaan::cfa(paste(m, "\n f =~ 1 * x4\n x4 ~~ 0 * x4"), d, meanstructure = TRUE)
  expect_error(item_fit(fit), "x4 \\(0\\).* item_fit\\(\\) needs a proper model")
})

test_that("the default number of replicates lets Holm's correction reject", {
  expect_identical(.item_fit_n_sim(3), 99L)
  expect_identical(.item_fit_n_sim(5), 100L)
  expect_identical(.item_fit_n_sim(6), 120L)
  expect_identical(.item_fit_n_sim(12), 240L)
  # The smallest p-value of one item, corrected for all items, is below 0.05
  J <- 1:200
  smallest <- vapply(J, function(j) {
    stats::p.adjust(c(1 / (.item_fit_n_sim(j) + 1), rep(1, j - 1)), "holm")[1]
  }, 0)
  expect_true(all(smallest < 0.05))
})

test_that("p-values: replicates at least as large, values that are not finite", {
  ref <- cbind(c(1, 2, 3, 4), c(1, NaN, Inf, 2), c(1, 2, 3, 4), c(1, 2, 3, Inf))
  expect_equal(.item_fit_p_values(c(3, 5, NaN, Inf), ref), c(3, 3, NA, 2) / 5)
})

test_that("a refit equals the user's own call for other data", {
  skip_on_cran()
  # The own call, evaluated for the observed data and for data simulated from this fit
  check <- function(call, data) {
    fit  <- call(data)
    info <- model_info(fit)
    dat  <- .item_fit_data(fit, info)
    spec <- .item_fit_refit_spec(fit, info)
    expect_lt(.item_fit_check_refit(fit, dat, spec), 1e-6)
    sim  <- withr::with_seed(1, .item_fit_simulate(.item_fit_params(fit, info, dat), dat))
    new  <- as.data.frame(do.call(rbind, sim))
    if (info$n_groups > 1L) new$school <- rep(info$group_labels, vapply(sim, nrow, 1L))
    est  <- function(x) lavaan::parTable(x)$est
    expect_equal(est(.item_fit_refit(sim, spec)), est(suppressWarnings(call(new))), tolerance = 1e-5)
    expect_gt(max(abs(est(.item_fit_refit(sim, spec)) - est(fit))), 0.01)
  }
  m <- "visual =~ x1 + x2 + x3\n textual =~ x4 + a*x5 + b*x6\n a == b"
  # FIML, robust, equal parameters in two groups, one of them freed
  check(function(d) {
    lavaan::cfa(m, d, group = "school", missing = "ml", estimator = "MLR",
                group.equal = c("loadings", "intercepts"), group.partial = "x2 ~ 1")
  }, .hs_cont(n_miss = 30))
  # Bounds that lavaan computes from the data, and which must not be kept from the observed data
  check(function(d) lavaan::cfa(m, d, bounds = "standard", meanstructure = TRUE), .hs_cont())
  # Ordinal and continuous items, theta, pairwise
  mixed <- .hs_ord(ordinal = c("x1", "x2", "x3"))
  mixed$x1[1:20] <- mixed$x4[11:40] <- NA
  check(function(d) {
    lavaan::cfa(m, d, ordered = c("x1", "x2", "x3"), parameterization = "theta", missing = "pairwise")
  }, mixed)
})

test_that("a model that cannot be fitted again from its table and options is an error", {
  skip_on_cran()
  # The user's weight matrix is not part of the options
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3 + x4", lavaan::HolzingerSwineford1939,
                     estimator = "WLS", meanstructure = TRUE,
                     WLS.V = diag(c(rep(1, 4), 1:10)), NACOV = diag(14))
  expect_error(if_run(fit), "gave other estimates")
})

test_that("simulated data have the model-implied moments and the missing values of the data", {
  skip_on_cran()
  fit  <- if_fit("mixed_mg")
  info <- model_info(fit)
  par  <- .item_fit_params(fit, info, .item_fit_data(fit, info))
  M    <- 1e5
  ov   <- info$observed_variables
  big  <- matrix(0, M, length(ov), dimnames = list(NULL, ov))
  sim  <- withr::with_seed(1, .item_fit_simulate(par, list(big, big)))
  implied <- lavaan::lavInspect(fit, "implied")
  # Standard errors: 1 / sqrt(1e5) = 0.003 for standardized values and at most half of it for shares
  for (g in 1:2) {
    y  <- sim[[g]]
    m  <- implied[[g]]
    x3 <- (y[, "x3"] - m$mean[["x3"]]) / sqrt(m$cov["x3", "x3"])
    expect_lt(abs(mean(x3)), 0.015)
    expect_lt(abs(stats::var(x3) - 1), 0.02)
    for (j in c("x1", "x2")) {
      th <- m$th[paste0(j, "|t", 1:2)]
      expect_lt(max(abs(cumsum(tabulate(y[, j], 3) / M)[1:2] - stats::pnorm(th))), 0.008)
      # E(x3 | highest category) P(highest category) = rho dnorm(threshold)
      rho <- stats::cov2cor(m$cov)["x3", j]
      expect_lt(abs(mean(x3 * (y[, j] == 3)) - rho * stats::dnorm(th[[2]])), 0.015)
    }
  }

  info <- model_info(if_fit("miss"))
  dat  <- .item_fit_data(if_fit("miss"), info)
  sim  <- .item_fit_simulate(.item_fit_params(if_fit("miss"), info, dat), dat)
  expect_identical(is.na(sim[[1]]), is.na(dat[[1]]))
})

test_that("p-values and simulated curves equal a plain loop over simulated datasets", {
  skip_on_cran()
  fit  <- if_fit("ord")
  info <- model_info(fit)
  dat  <- .item_fit_data(fit, info)
  par  <- .item_fit_params(fit, info, dat)
  # One dataset: simulated, fitted with the user's call, plausible values, statistics by hand.
  # future_map() gives each its random numbers, as in item_fit().
  loop <- function(i) {
    y  <- as.data.frame(.item_fit_simulate(par, dat)[[1]])
    f  <- lavaan::cfa("visual =~ x1 + x2 + x3", y, ordered = names(y), estimator = "WLSMV")
    # the codes 0, 1, 2 of the data shift expected and observed values alike
    if_hand_bins(f, plausible_values(f))
  }
  hand <- withr::with_seed(1, {
    obs <- if_from_bins(if_hand_bins(fit, plausible_values(fit)))$q1
    ref <- furrr::future_map(1:6, loop, .options = furrr::furrr_options(seed = TRUE))
    q1  <- vapply(ref, function(b) if_from_bins(b)$q1, numeric(3))
    (1 + rowSums(q1 >= obs)) / 7
  })
  res <- if_run(fit, n_sim = 6)
  # No dataset was drawn again, otherwise the loop above would have to do so, too
  expect_identical(sum(attr(res, "lavdiag_item_fit_meta")$redrawn), 0L)
  expect_equal(res$p_value, hand)
  expect_equal(res$p_adjusted, stats::p.adjust(hand, "holm"))
  # Mean residuals per bin, averaged over the draws
  sim <- attr(res, "lavdiag_item_fit_bins")$simulated
  expect_identical(dim(sim), c(6L, 10L, 3L))
  for (j in c("x1", "x2", "x3")) {
    curves <- lapply(ref, function(b) with(b[b$item == j, ], tapply(resid, bin, mean)))
    expect_equal(sim[, , paste0("1:", j)], do.call(rbind, curves), tolerance = 1e-4, ignore_attr = TRUE)
  }
})

test_that("groups and missing data: statistics by hand, correction within the group", {
  skip_on_cran()
  res <- if_run(if_fit("mixed_mg"), n_sim = 4, p_adjust = "bonferroni")
  expect_hand(res, if_fit("mixed_mg"))
  expect_identical(res$.gid, rep(1:2, each = 3))
  expect_identical(res$.group, rep(c("Pasteur", "Grant-White"), each = 3))
  expect_equal(res$p_adjusted, pmin(1, 3 * res$p_value))           # 3 items, not 6
  expect_identical(attr(res, "lavdiag_item_fit_meta")$p_adjust, "bonferroni")

  res <- if_run(if_fit("miss"), n_sim = 1)
  expect_hand(res, if_fit("miss"))
  expect_identical(res$n, rep(540L, 5))                            # 60 of 600 missing per item
})

test_that("Q1 that is not a number gives NA with a warning", {
  skip_on_cran()
  # Rare in real data: a bin whose cases have no residual variance and residuals of zero
  local_mocked_bindings(.item_fit_moments = function(par, j, eta, scores) {
    list(mean = eta[, 1], var = rep(if (j == 2) NaN else 1, nrow(eta)))
  })
  expect_warning(res <- if_run(if_fit("cont"), n_sim = 9), "Q1 is not defined for x2,")
  expect_identical(is.na(res$q1), c(FALSE, TRUE, FALSE))
  expect_identical(is.na(res$p_value), c(FALSE, TRUE, FALSE))
  expect_true(all(is.finite(res$rmsd)))
  expect_equal(res$p_adjusted[-2], stats::p.adjust(res$p_value[-2], "holm"))
  expect_identical(attr(res, "lavdiag_item_fit_meta")$n_nonfinite, 9L)
})

test_that("datasets that cannot be used are drawn again and counted, up to a limit", {
  skip_on_cran()
  # The highest category of r4 has 2 of 200 cases, so many simulated datasets lack it
  d <- .make_rescov_data(n = 200)
  d$r4 <- ifelse(seq_len(200) <= 2, 3L, pmin(d$r4, 2L))
  fit <- lavaan::cfa("F =~ r1 + r2 + r3 + r4", d, ordered = names(d))
  expect_message(res <- item_fit(fit, n_sim = 20, n_draws = 1, seed = 1, plan = "sequential"),
                 "drawn again \\(.*missing category")
  meta <- attr(res, "lavdiag_item_fit_meta")
  expect_gt(meta$redrawn[["missing category"]], 0L)
  expect_identical(meta[c("n_sim", "n_draws", "n_bins")], list(n_sim = 20L, n_draws = 1L, n_bins = 10L))

  local_mocked_bindings(.item_fit_try = function(...) list(reason = "not converged"))
  expect_error(if_run(fit), "could not be used \\(100 not converged\\)")
})

test_that("a seed gives the same result with any number of workers and keeps the session's RNG", {
  skip_on_cran()
  local_restore_plan()
  set.seed(42)
  before <- .Random.seed
  res <- if_run(if_fit("cont"), n_sim = 9)
  expect_identical(.Random.seed, before)
  expect_false(identical(item_fit(if_fit("cont"), n_sim = 9, seed = 2, plan = "none")$q1, res$q1))

  skip_if(exists(".__DEVTOOLS__", asNamespace("lavDiag")),
          "Workers load the installed lavDiag, not the code of load_all()")
  par <- item_fit(if_fit("cont"), n_sim = 9, seed = 1, plan = "multisession", workers = 2, verbose = FALSE)
  expect_identical(par, res)
  expect_true(inherits(future::plan(), "sequential"))
})

test_that("item_fit() keeps to the limit on cores and restores the plan", {
  # With 2 cores (CRAN), the default is one worker, i.e. a sequential plan
  local_cran_cores()
  local_restore_plan()
  main <- Sys.getpid()
  # Q1 of a replicate is larger than the observed one if it is computed in this process
  local_mocked_bindings(.item_fit_replicate = function(r, job) {
    list(q1 = rep(if (Sys.getpid() == main) 1e6 else 0, 3), curves = matrix(0, 10, 3), redrawn = 0L)
  })
  res <- item_fit(if_fit("cont"), n_sim = 1, seed = 1, verbose = FALSE)
  expect_equal(res$p_value, rep(1, 3))
  expect_true(inherits(future::plan(), "sequential"))
})
