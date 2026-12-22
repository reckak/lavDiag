# Check of the global envelope code of the package, .global_envelope() in
# R/resid_reference_helpers.R, against the GET package (Myllymaki & Mrkvicka,
# 2024), whose authors proposed the method. GET is not a dependency of lavDiag;
# install it from CRAN to run this script. Run from the repository root; single
# process, one to two minutes:
#
#   Rscript dev/simulations/hopper-reference/check_envelope_get.R
#
# Random sets of an observed and n simulated curves are given to both functions
# (extreme rank length ordering), with both alternatives, several levels, numbers
# of curves and lengths of the curve, without ties and with ties (rounded values
# and columns of zeros, like residual correlations without sampling variance).
# With s = n + 1 curves and alpha = 1 - level, the script shows that
#
# 1. the p-values agree in every case;
# 2. the limits agree exactly whenever alpha * s is a whole number;
# 3. otherwise GET leaves one more curve out of the envelope, so that the limits
#    of .global_envelope() can be slightly wider. This includes the default of
#    hopper_plot() and resid_reference(): n_draws = 5000, s = 5001, level 0.95,
#    alpha * s = 250.05.
#
# Why 3: Definition 2.1 (Myllymaki & Mrkvicka, 2024, p. 8) takes as critical value
# the largest of the measures M_i such that at most alpha * s curves have a smaller
# one, and .global_envelope() follows it: at most floor(alpha * s) curves, here
# 250, are left out. GET 1.0-9 (GET:::critical()) takes the
# floor((1 - alpha) * s)-th largest measure instead, which leaves out
# ceiling(alpha * s) curves, here 251. The script confirms that this is the whole
# difference: .global_envelope() at the level at which ceiling(alpha * s) curves
# may be left out returns the limits of GET (column "limits*").
#
# The consequence for the interpretation: a curve whose p-value is
# ceiling(alpha * s) / s, just above alpha, lies outside the envelope of GET
# although the test does not reject. With .global_envelope(), a curve leaves the
# envelope if and only if p <= alpha. The columns "igi" count, over all s curves of
# the sets without ties, the curves for which the envelope and the p-value disagree:
# none for .global_envelope(), as a rule one per set for GET if alpha * s is not
# whole. (With ties the property can fail for both, see Appendix A, p. 35, of the
# paper.)
#
# Myllymaki, M., & Mrkvicka, T. (2024). GET: Global envelopes in R. Journal of
# Statistical Software, 111(3), 1-40. doi:10.18637/jss.v111.i03

if (!requireNamespace("GET", quietly = TRUE)) {
  stop("This check needs the GET package: install.packages(\"GET\").", call. = FALSE)
}
if (!file.exists(file.path("R", "resid_reference_helpers.R"))) {
  stop("Run this script from the root of the lavDiag repository.", call. = FALSE)
}
devtools::load_all(".", quiet = TRUE)
options(width = 160)
set.seed(20261222)

# One set of curves: correlated normal values, the observed curve sometimes with a
# larger spread so that small p-values occur
curve_set <- function(n, d, ties) {
  L   <- matrix(rnorm(d * d), d) / sqrt(d)
  sim <- matrix(rnorm(n * d), n) %*% L
  obs <- as.numeric(rnorm(d) %*% L) * sample(c(1, 1.5, 2.5), 1)
  if (ties) {
    sim <- round(sim, 1)
    obs <- round(obs, 1)
    sim[, d] <- obs[d] <- 0
  }
  list(obs = obs, sim = sim)
}

# Number of curves for which "outside the envelope" and "p <= alpha" disagree;
# `n_less` is s times the measure, so that p <= alpha is a comparison of counts
igi_errors <- function(curves, lower, upper, p_all, alpha) {
  s <- nrow(curves)
  outside <- rowSums(sweep(curves, 2, upper, ">") | sweep(curves, 2, lower, "<")) > 0
  sum(outside != (p_all * s <= alpha * s + 1e-8))
}

one <- function(n, d, level, alternative, ties) {
  x     <- curve_set(n, d, ties)
  s     <- n + 1
  alpha <- 1 - level
  get <- GET::global_envelope_test(
    GET::create_curve_set(list(r = seq_len(d), obs = x$obs, sim_m = t(x$sim))),
    type = "erl", alpha = alpha, alternative = alternative
  )
  own <- .global_envelope(x$obs, x$sim, level, alternative)
  # allow as many curves outside as GET does
  k    <- s - floor((1 - alpha) * s)
  own2 <- .global_envelope(x$obs, x$sim, 1 - k / s, alternative)
  diff_limits <- function(e) {
    lower <- if (alternative == "greater") 0 else max(abs(e$lower - get$lo))
    max(abs(e$upper - get$hi), lower)
  }
  # p-values of all s curves from the measure of GET
  m      <- attr(get, "M")
  p_all  <- rank(m, ties.method = "max") / s
  curves <- rbind(x$obs, x$sim)
  lower  <- if (alternative == "greater") rep(-Inf, d) else get$lo
  data.frame(
    s = s, level = level, alternative = alternative, ties = ties,
    alpha_s = alpha * s,
    p_own = own$p_value, p_diff = abs(own$p_value - attr(get, "p")),
    limits = diff_limits(own), limits2 = diff_limits(own2),
    wider = all(own$upper >= get$hi) && (alternative == "greater" || all(own$lower <= get$lo)),
    igi_get = igi_errors(curves, lower, get$hi, p_all, alpha),
    igi_own = igi_errors(curves, own$lower, own$upper, p_all, alpha)
  )
}

design <- expand.grid(
  d = c(2, 15, 60), level = c(0.8, 0.9, 0.95, 0.99),
  alternative = c("greater", "two.sided"), ties = c(FALSE, TRUE),
  n = c(199, 499, 999, 1000, 2000, 5000), stringsAsFactors = FALSE
)
design <- design[rep(seq_len(nrow(design)), ifelse(design$n < 2000, 5, 1)), ]
res <- do.call(rbind, Map(one, design$n, design$d, design$level,
                          design$alternative, design$ties))
res$whole <- abs(res$alpha_s - round(res$alpha_s)) < 1e-8

cat("GET ", utils::packageDescription("GET")$Version, ", ", nrow(res), " sets of curves, ",
    sum(res$p_own <= 1 - res$level), " of them with p <= alpha\n\n", sep = "")
cat("p_diff, limits: largest absolute difference to GET; limits*: the same if .global_envelope()\n",
    "may leave out ceiling(alpha * s) curves; igi: curves for which envelope and p-value disagree\n",
    "(sets without ties)\n\n",
    sep = "")
tab <- do.call(rbind, lapply(split(res, list(res$level, res$s), drop = TRUE), function(x) {
  data.frame(
    s = x$s[1], level = x$level[1], alpha_s = x$alpha_s[1], whole = x$whole[1], sets = nrow(x),
    p_diff = max(x$p_diff), limits = max(x$limits), `limits*` = max(x$limits2),
    no_ties = sum(!x$ties), igi_get = sum(x$igi_get[!x$ties]), igi_own = sum(x$igi_own[!x$ties]),
    check.names = FALSE
  )
}))
print(tab, row.names = FALSE, digits = 3)

checks <- c(
  "p-values agree in every case"                              = all(res$p_diff < 1e-12),
  "limits identical if alpha * s is a whole number"           = all(res$limits[res$whole] == 0),
  "otherwise never narrower than those of GET"                = all(res$wider),
  "limits identical if as many curves may be left out as in GET" = all(res$limits2 == 0),
  "envelope and p-value of .global_envelope() always agree (sets without ties)" =
    all(res$igi_own[!res$ties] == 0)
)
cat("\n", paste0(ifelse(checks, "ok      ", "FAILED  "), names(checks), "\n"), sep = "")
if (!all(checks)) stop("The check against GET failed.", call. = FALSE)
