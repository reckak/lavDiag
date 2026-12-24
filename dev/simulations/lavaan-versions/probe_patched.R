# What would it take to support older versions of lavaan by code? The two known
# incompatibilities of the references are patched IN MEMORY ONLY (nothing in the package
# source is changed), to see what else fails:
#   1. lavTech(fit, "constraints.nullspace") (lavaan 0.7-3 and later)
#      -> the internal slot fit@Model@eq.constraints.K
#   2. lavResiduals(h1_acov = ) -> h1.acov
# The script prints one line per call of resid_reference(): the error, or the sum of the
# absolute numbers of the returned table (10 significant digits), to compare versions.
#
# Usage, from the repository root:
#   R_LIBS=<library> Rscript --vanilla dev/simulations/lavaan-versions/probe_patched.R \
#     <out.rds> > dev/simulations/lavaan-versions/results/probe_patched_<version>.log
#     <library>  library with the lavaan under test and with the lavDiag under test
out_file <- commandArgs(trailingOnly = TRUE)[[1]]
suppressMessages({ library(lavaan); library(lavDiag) })
future::plan(future::sequential)
grDevices::pdf(NULL)
ns <- asNamespace("lavDiag")
cat("lavaan", as.character(utils::packageVersion("lavaan")), "\n")

orig_tech <- get(".resid_ref_tech", ns)
patched_tech <- function(fit, what) {
  if (identical(what, "constraints.nullspace")) {
    r <- tryCatch(lavaan::lavTech(fit, what), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    K <- fit@Model@eq.constraints.K
    if (!isTRUE(fit@Model@eq.constraints) || !length(K)) return(NULL)
    return(K)
  }
  orig_tech(fit, what)
}
environment(patched_tech) <- environment(orig_tech)
utils::assignInNamespace(".resid_ref_tech", patched_tech, ns)

f <- get(".resid_acov_check_se", ns)
txt <- deparse(body(f))
stopifnot(any(grepl("h1_acov = \"structured\"", txt, fixed = TRUE)))
body(f) <- parse(text = paste(sub("h1_acov = \"structured\"", "h1.acov = \"structured\"", txt, fixed = TRUE),
                              collapse = "\n"))[[1]]
utils::assignInNamespace(".resid_acov_check_se", f, ns)

hs_model <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
hs <- lavaan::HolzingerSwineford1939
hs_na <- hs; set.seed(11); for (v in paste0("x", 1:9)) hs_na[sample(nrow(hs), 20), v] <- NA
fits <- list(
  hs_ml     = function() cfa(hs_model, data = hs),
  hs_mlr    = function() cfa(hs_model, data = hs, estimator = "MLR"),
  hs_mg     = function() cfa(hs_model, data = hs, group = "school"),
  hs_mg_eq  = function() cfa(hs_model, data = hs, group = "school", group.equal = "loadings"),
  hs_eq     = function() cfa("visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + b*x5 + b*x6\nspeed =~ x7 + x8 + x9", data = hs),
  hs_fiml   = function() cfa(hs_model, data = hs_na, missing = "ml"),
  hs_ord    = function() lavDiag:::.fit_hs_ord(),
  mixed     = function() lavDiag:::.fit_mixed(),
  mixed_th  = function() lavDiag:::.fit_mixed(parameterization = "theta"),
  mixed_mg  = function() lavDiag:::.fit_mixed_mg()
)
digest <- function(x) {
  num <- function(v) if (is.numeric(v)) sum(abs(v[is.finite(v)])) else 0
  if (inherits(x, "ggplot")) x <- x$data
  if (is.data.frame(x)) signif(sum(vapply(x, num, numeric(1))), 10) else NA_real_
}
run <- function(expr) {
  w <- character()
  r <- withCallingHandlers(
    tryCatch(force(expr), error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(status = if (inherits(r, "error")) "ERROR" else "ok",
       error = if (inherits(r, "error")) conditionMessage(r) else NA_character_,
       warning = if (length(w)) paste(unique(w), collapse = " || ") else NA_character_,
       digest = if (inherits(r, "error")) NA_real_ else digest(r))
}
res <- list()
for (fn in names(fits)) {
  fit <- suppressWarnings(fits[[fn]]())
  calls <- list(
    "resid_reference(robust)"     = quote(resid_reference(fit, reference = "robust", n_draws = 500, seed = 1)),
    "resid_reference(normal)"     = quote(resid_reference(fit, reference = "normal", n_draws = 500, seed = 1)),
    "resid_reference(robust, obs)" = quote(resid_reference(fit, reference = "robust", n_draws = 500, seed = 1, information = "observed")),
    "resid_reference(robust, qq)" = quote(resid_reference(fit, reference = "robust", n_draws = 500, seed = 1, plot = "qq")),
    "resid_reference(normal, qq)" = quote(resid_reference(fit, reference = "normal", n_draws = 500, seed = 1, plot = "qq"))
  )
  for (cn in names(calls)) {
    r <- run(eval(calls[[cn]]))
    res[[length(res) + 1L]] <- data.frame(fit = fn, call = cn, status = r$status, error = r$error,
                                          warning = r$warning, digest = r$digest)
    cat(sprintf("%-9s %-30s %-5s %s\n", fn, cn, r$status,
                if (r$status == "ERROR") substr(gsub("\\s+", " ", r$error), 1, 230) else format(r$digest, digits = 10)))
  }
}
res <- do.call(rbind, res)
res$lavaan <- as.character(utils::packageVersion("lavaan"))
saveRDS(res, out_file)
