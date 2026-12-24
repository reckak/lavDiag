# Summary tables of the study of the resid_qq() envelope.
#
# Usage, from the repository root, after envelope_run.R:
#   Rscript dev/simulations/resid-qq-envelope/envelope_summarise.R [smoke]
#
# Reads the .rds files in results/ (with "smoke": results_smoke/) and writes two
# tables there. Stops if a file was computed with another set of tests (qq_read() in
# envelope_common.R). In both tables, a replicate is "used" if its status is "ok", i.e. if
# the fit converged and the envelope could be computed. Replicates with a negative variance
# estimate are used, because resid_qq() draws such models too; rej_admissible shows
# the rejection rate without them.
#
# summary.csv, one row per cell, variant and test
#   cell, p, type, truth, N, variant
#                    p indicators; data type; truth = "null" (correct model) or
#                    "misspec" (one omitted residual covariance of 0.10); variant =
#                    fit and reference: A = ML with default standard errors, B = MLR,
#                    no letter = WLSMV; B_robust = observed, B_hybrid = expected
#                    information in the covariance matrix. Details at qq_variants() in
#                    envelope_common.R
#   statistic        test statistic of the Q-Q envelope, see QQ_STATISTICS in
#                    envelope_common.R (resid_qq() uses `ctail10`), or `hopper15`, the
#                    test of hopper_plot() with the covariance matrix of the variant
#  Depending on the statistic:
#   rej, se_rej      rejection rate at the nominal level 0.05 (p <= 0.05, equivalent to
#                    a point outside the envelope) and its Monte Carlo standard error
#                    sqrt(rej (1 - rej) / used). All statistics of a cell use the same
#                    datasets and draws, so differences between them are more precise
#                    than these standard errors suggest
#   se_nominal       the standard error if the true rate were 0.05, for comparing rej
#                    with the nominal level
#   n_rej, used      the counts behind rej: rejected and used replicates
#   rej_admissible   rejection rate without the replicates with a negative variance
#   out_lower_tail, out_centre, out_upper_tail
#                    share of replicates with a point outside the envelope among the
#                    lowest 10 %, the central 80 % and the highest 10 % of all
#                    positions. A replicate can count in several columns. NA for hopper15
#   mean_n_out       mean number of points outside among the rejected replicates
#  Not depending on the statistic, the same in all rows of a cell and variant:
#   R                replicates run
#   n_nonconverged, n_fit_error, n_engine_error
#                    replicates without an envelope, by reason
#   n_neg_var        replicates with a negative variance estimate
#   mean_z, se_mean_z
#                    mean of the observed z-statistics over the pairs, averaged over the
#                    replicates, and the Monte Carlo standard error of this average. The
#                    reference assumes 0; a shift moves the centre of the plot, where the
#                    envelope is narrowest
#   sd_mean_z, sd_mean_sim
#                    standard deviation over the replicates of the mean of the observed
#                    z-statistics, and the same quantity under the reference (standard
#                    deviation over the simulated curves of the curve mean, averaged over
#                    the replicates). Equal if the reference describes correctly how much
#                    the location of the points varies between datasets
#   sd_z, mean_sd_sim
#                    standard deviation of the z-statistics within a curve: average over
#                    the replicates for the observed curve and under the reference
#   n_mean_cor, se_n_mean_cor
#                    N times the mean residual correlation, averaged over the replicates,
#                    and its Monte Carlo standard error. Constant over N if the residual
#                    correlations have a bias of order 1 / N
#   hopper_abs_cor, hopper_limit
#                    largest absolute residual correlation and the simultaneous limit of
#                    `hopper15` for it, averaged over the replicates
#   diag_leaves      share of replicates in which the diagonal of the plot lies outside
#                    the envelope of the statistic `full` at some position
#   sec              mean elapsed seconds per replicate (data, fits, all variants and
#                    statistics)
#
# limits.csv, one row per cell, variant, statistic (`full`, `tail10`, `k10`) and position.
# Positions that a statistic does not use are left out.
#   position, k      name and number of the position among the m ordered points, see
#                    qq_positions() in envelope_common.R
#   expected         N(0, 1) quantile, the x coordinate of the point
#   median, lower, upper
#                    means over the replicates of the simulated median and of the limits
#   z_q025, z_q500, z_q975
#                    empirical quantiles of the observed z-statistic at this position
#                    over the replicates. z_q500 is the target of `median`. The other
#                    two describe the spread at one position; the limits hold for all
#                    positions at once and are therefore wider
#   perfect_lower, perfect_upper
#                    95 % envelope of the observed curves of all used replicates, by the
#                    same method and statistic: the limits of a reference that knows the
#                    distribution of the ordered z-statistics, and the target of `lower`
#                    and `upper`. Only for the correct model. About 2.5 % of `used` curves
#                    are left out on each side, which makes these limits imprecise for few
#                    replicates; NA for fewer than 100
#   below, above     share of replicates with z below `lower` / above `upper` at this
#                    position

QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
source(file.path(QQ_DIR, "envelope_common.R"))

QQ_MIN_PERFECT <- 100L   # fewest replicates for perfect_lower and perfect_upper

# Rows of summary.csv for one cell and variant
qq_summary_rows <- function(x, v) {
  a <- x$rows[x$rows$variant == v, ]
  u <- a[a$status == "ok", ]
  n <- nrow(u)
  common <- data.frame(
    R = x$R,
    n_nonconverged = sum(a$status == "nonconverged"),
    n_fit_error    = sum(a$status == "fit_error"),
    n_engine_error = sum(a$status == "engine_error"),
    n_neg_var      = sum(a$neg_var, na.rm = TRUE),
    mean_z         = round(mean(u$mean_z), 4),
    se_mean_z      = round(stats::sd(u$mean_z) / sqrt(n), 4),
    sd_mean_z      = round(stats::sd(u$mean_z), 4),
    sd_mean_sim    = round(mean(u$sd_mean_sim), 4),
    sd_z           = round(mean(u$sd_z), 3),
    mean_sd_sim    = round(mean(u$mean_sd_sim), 3),
    n_mean_cor     = round(x$cell$N * mean(u$mean_cor), 3),
    se_n_mean_cor  = round(x$cell$N * stats::sd(u$mean_cor) / sqrt(n), 3),
    hopper_abs_cor = round(mean(u$hopper_abs_cor), 4),
    hopper_limit   = round(mean(u$hopper_limit), 4),
    diag_leaves    = round(mean(u$diag_inside == 0), 4),
    sec            = round(mean(x$sec), 2)
  )
  do.call(rbind, lapply(QQ_TESTS, function(s) {
    t <- x$tests[x$tests$variant == v & x$tests$statistic == s, ]
    stopifnot(length(t$rep) == n, t$rep == u$rep)
    rej <- t$p_value <= 1 - x$level
    # intrinsic graphical interpretation of the envelope (no ties in these models)
    if (any((t$n_out > 0) != rej)) {
      warning(x$cell$id, ", ", v, ", ", s, ": p-value and envelope disagree in some replicates.",
              call. = FALSE)
    }
    data.frame(
      cell = x$cell$id, p = x$cell$p, type = x$cell$type,
      truth = if (x$cell$misspec) "misspec" else "null", N = x$cell$N, variant = v, statistic = s,
      rej            = round(mean(rej), 4),
      se_rej         = round(sqrt(mean(rej) * (1 - mean(rej)) / n), 4),
      se_nominal     = round(sqrt(0.05 * 0.95 / n), 4),
      n_rej          = sum(rej),
      used           = n,
      rej_admissible = round(mean(rej[u$neg_var == 0]), 4),
      out_lower_tail = round(mean(t$out_lower_tail), 4),
      out_centre     = round(mean(t$out_centre), 4),
      out_upper_tail = round(mean(t$out_upper_tail), 4),
      mean_n_out     = if (any(rej)) round(mean(t$n_out[rej]), 1) else NA,
      common
    )
  }))
}

# Rows of limits.csv for one cell, variant and statistic
qq_limit_rows <- function(x, v, s) {
  a  <- x$rows[x$rows$variant == v, ]
  ok <- a$status == "ok"
  if (!any(ok)) return(NULL)
  u  <- a[ok, ]
  z  <- x$z[[v]][ok, , drop = FALSE]
  k  <- qq_positions(ncol(z))
  # one group in this study
  k  <- k[k %in% qq_columns(QQ_STATISTICS[QQ_STATISTICS$statistic == s, ], rep("1", ncol(z)))$columns]
  at <- function(what) as.matrix(u[paste(what, names(k), sep = "_")])
  lower <- at(paste0(s, "_lower"))
  upper <- at(paste0(s, "_upper"))
  q  <- apply(z[, k, drop = FALSE], 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE)
  perfect <- if (!x$cell$misspec && nrow(z) >= QQ_MIN_PERFECT) {
    # the envelope treats the first curve and the others alike
    qq_test(s, z[1L, ], z[-1L, , drop = FALSE], rep("1", ncol(z)), x$level)
  } else {
    list(lower = rep(NA_real_, ncol(z)), upper = rep(NA_real_, ncol(z)))
  }
  data.frame(
    cell = x$cell$id, variant = v, statistic = s, position = names(k), k = unname(k),
    expected = round(colMeans(at("expected")), 3),
    median = round(colMeans(at("median")), 3), z_q500 = round(q[2L, ], 3),
    lower = round(colMeans(lower), 3), perfect_lower = round(perfect$lower[k], 3),
    upper = round(colMeans(upper), 3), perfect_upper = round(perfect$upper[k], 3),
    z_q025 = round(q[1L, ], 3), z_q975 = round(q[3L, ], 3),
    below = round(colMeans(at("z") < lower), 4),
    above = round(colMeans(at("z") > upper), 4),
    row.names = NULL
  )
}

qq_summarise <- function(out_dir = QQ_OUT) {
  g     <- qq_cells()
  files <- file.path(out_dir, paste0(g$id, ".rds"))
  found <- file.exists(files)
  if (!any(found)) stop("No results in ", basename(out_dir), ".", call. = FALSE)
  if (!all(found)) message("Cells without results: ", paste(g$id[!found], collapse = ", "))
  tab <- lim <- list()
  messages <- list()
  for (x in qq_read(files[found])) {
    for (v in qq_variants(x$cell$type)$variant) {
      tab[[length(tab) + 1L]] <- qq_summary_rows(x, v)
      for (s in QQ_LIMITS_OF) lim[[length(lim) + 1L]] <- qq_limit_rows(x, v, s)
    }
    r <- x$rows[!is.na(x$rows$message), ]
    if (nrow(r)) messages[[x$cell$id]] <- data.frame(cell = x$cell$id, r[c("variant", "status", "message")])
  }
  tab <- do.call(rbind, tab)
  lim <- do.call(rbind, lim)
  utils::write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
  utils::write.csv(lim, file.path(out_dir, "limits.csv"), row.names = FALSE)

  op <- options(width = 250)
  on.exit(options(op))
  first <- tab[tab$statistic == QQ_TESTS[1L], ]
  rates <- matrix(tab$rej, ncol = length(QQ_TESTS), byrow = TRUE, dimnames = list(NULL, QQ_TESTS))
  cat("Rejection rates by test:\n")
  print(data.frame(first[c("cell", "variant", "used", "se_nominal")], rates), row.names = FALSE)
  cat("\nValues that do not depend on the test:\n")
  print(first[c("cell", "variant", "R", "n_nonconverged", "n_fit_error", "n_engine_error", "n_neg_var",
                "mean_z", "se_mean_z", "sd_mean_z", "sd_mean_sim", "sd_z", "mean_sd_sim", "n_mean_cor",
                "se_n_mean_cor", "hopper_abs_cor", "hopper_limit", "diag_leaves", "sec")],
        row.names = FALSE)
  if (length(messages)) {
    m <- do.call(rbind, messages)
    m$message <- substr(gsub("\\s+", " ", m$message), 1L, 150L)
    m <- stats::aggregate(list(count = rep(1L, nrow(m))), m, sum)
    cat("\nErrors and warnings of the fits and of the engine:\n")
    print(m, row.names = FALSE, right = FALSE)
  }
  invisible(list(summary = tab, limits = lim))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L || (length(args) && args[1] != "smoke")) {
    stop("Usage: envelope_summarise.R [smoke]", call. = FALSE)
  }
  qq_summarise(if (length(args)) paste0(QQ_OUT, "_smoke") else QQ_OUT)
}
