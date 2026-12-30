# Residuals of lavaan for models with a covariate, with conditional.x = TRUE and FALSE.
# See README.md in this directory. Run from the repository root:
#   Rscript dev/simulations/conditional-x-residuals/run.R
# Writes summary.csv and direct_effect.csv. Needs lavaan only, not lavDiag.

dir_out <- "dev/simulations/conditional-x-residuals"
n_rep   <- 400L
n       <- 500L
items   <- paste0("y", 1:4)
model   <- "f =~ y1 + y2 + y3 + y4\nf ~ x"

# One factor with the loadings .8, .7, .6 and .9, the effect .5 of x on the factor and the effect
# `direct` of x on y4; ordinal items have three categories
make_data <- function(n, items_type, x_type, direct = 0) {
  x <- if (x_type == "binary") stats::rbinom(n, 1, 0.5) else stats::rnorm(n)
  f <- 0.5 * x + stats::rnorm(n)
  y <- sapply(c(0.8, 0.7, 0.6, 0.9), function(l) l * f + stats::rnorm(n))
  y[, 4] <- y[, 4] + direct * x
  if (items_type == "ordinal") y <- apply(y, 2, function(v) as.integer(cut(v, c(-Inf, -0.6, 0.7, Inf))))
  stats::setNames(data.frame(y, x), c(items, "x"))
}

# Residuals and standard errors of one data set, one row per pair; NULL without convergence
residuals_of <- function(d, items_type, conditional) {
  fit <- suppressWarnings(lavaan::sem(
    model, d, ordered = if (items_type == "ordinal") items, conditional.x = conditional,
    meanstructure = TRUE
  ))
  if (!lavaan::lavInspect(fit, "converged")) return(NULL)
  r <- lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE, summary = FALSE)
  plain <- function(name) unclass(r[[name]])
  low <- which(lower.tri(diag(4)), arr.ind = TRUE)
  cov <- if (conditional) "res.cov" else "cov"
  value <- function(suffix) {
    m <- plain(paste0(cov, suffix))
    with_x <- if (conditional) plain(paste0("res.slopes", suffix))[items, "x"] else m[items, "x"]
    c(m[items, items][low], with_x)
  }
  data.frame(
    pair  = c(paste(items[low[, 2]], items[low[, 1]], sep = "-"), paste0(items, "-x")),
    resid = value(""), se = value(".se"), z = value(".z")
  )
}

run_cell <- function(i, cells) {
  cell <- cells[i, ]
  # the same data for both values of conditional.x
  data_id <- match(paste(cell$items, cell$x), unique(paste(cells$items, cells$x)))
  res <- lapply(seq_len(n_rep), function(k) {
    set.seed(10000L * data_id + k)
    residuals_of(make_data(n, cell$items, cell$x), cell$items, cell$conditional.x)
  })
  ok  <- !vapply(res, is.null, logical(1))
  res <- do.call(rbind, res[ok])
  out <- lapply(split(res, factor(res$pair, unique(res$pair))), function(r) data.frame(
    pair = r$pair[1], n_converged = sum(ok), sd_resid = stats::sd(r$resid), mean_se = mean(r$se),
    ratio = mean(r$se) / stats::sd(r$resid), rejected_05 = mean(abs(r$z) > stats::qnorm(0.975))
  ))
  cbind(cell, do.call(rbind, out), row.names = NULL)
}

cells <- expand.grid(conditional.x = c(TRUE, FALSE), x = c("normal", "binary"),
                     items = c("ordinal", "continuous"), stringsAsFactors = FALSE)[3:1]

cl <- parallel::makeCluster(min(nrow(cells), max(1L, parallelly::availableCores() - 2L)))
parallel::clusterExport(cl, c("n_rep", "n", "items", "model", "make_data", "residuals_of"))
summary <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(nrow(cells)), run_cell, cells = cells))
parallel::stopCluster(cl)

# One large sample with a direct effect of x on y4 that the model leaves out
set.seed(1)
d <- make_data(2000, "ordinal", "normal", direct = 0.4)
direct <- do.call(rbind, lapply(c(TRUE, FALSE), function(cx) {
  cbind(conditional.x = cx, residuals_of(d, "ordinal", cx))
}))

digits <- function(x) { num <- vapply(x, is.double, logical(1)); x[num] <- round(x[num], 4); x }
utils::write.csv(digits(summary), file.path(dir_out, "summary.csv"), row.names = FALSE)
utils::write.csv(digits(direct), file.path(dir_out, "direct_effect.csv"), row.names = FALSE)
cat(R.version.string, "lavaan", as.character(utils::packageVersion("lavaan")), "\n")
