# Call every exported function of the installed lavDiag on a set of fits and record
# whether it runs, with which condition messages, and a numeric digest of the result
# (the sum of the absolute finite numbers in it). No parallel workers.
#
# Usage, from the repository root:
#   R_LIBS=<library> Rscript --vanilla dev/simulations/lavaan-versions/smoke.R <out.rds>
#     <library>  library with the lavaan under test and with the lavDiag under test
#     <out.rds>  one row per call; summarise.R reads <output directory>/<version>/smoke.rds
#
# Calls that stop with lavaan 0.7-4 too are refusals by design (for example `augment()`
# for a fit without a mean structure, or a reference for a model without degrees of
# freedom); summarise.R compares the other versions with 0.7-4.
args <- commandArgs(trailingOnly = TRUE)
out_file <- args[[1]]
suppressMessages({ library(lavaan); library(lavDiag) })
future::plan(future::sequential)
grDevices::pdf(NULL)
cat("lavaan", as.character(utils::packageVersion("lavaan")), "| lavDiag from",
    system.file(package = "lavDiag"), "\n")

hs_model <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
hs <- lavaan::HolzingerSwineford1939
hs_na <- hs; set.seed(11); for (v in paste0("x", 1:9)) hs_na[sample(nrow(hs), 20), v] <- NA

fits <- list(
  hs_ml    = function() cfa(hs_model, data = hs),
  hs_mlr   = function() cfa(hs_model, data = hs, estimator = "MLR"),
  hs_mg    = function() cfa(hs_model, data = hs, group = "school"),
  hs_fiml  = function() cfa(hs_model, data = hs_na, missing = "ml"),
  ord      = function() lavDiag:::.fit_ord(n = 300),
  mixed    = function() lavDiag:::.fit_mixed(),
  mixed_th = function() lavDiag:::.fit_mixed(parameterization = "theta"),
  mixed_mg = function() lavDiag:::.fit_mixed_mg()
)

digest <- function(x) {
  num <- function(v) if (is.numeric(v)) sum(abs(v[is.finite(v)])) else 0
  if (is.data.frame(x)) return(signif(sum(vapply(x, num, numeric(1))), 8))
  if (inherits(x, "ggplot")) return(digest(x$data))
  if (is.list(x)) {
    d <- vapply(x, function(e) {
      if (is.data.frame(e) || is.numeric(e)) digest(e) else 0
    }, numeric(1))
    return(signif(sum(d), 8))
  }
  if (is.numeric(x)) return(signif(num(x), 8))
  NA_real_
}

run <- function(expr) {
  w <- character(); m <- character()
  t0 <- proc.time()[["elapsed"]]
  r <- withCallingHandlers(
    tryCatch(force(expr), error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
    message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") }
  )
  list(
    status  = if (inherits(r, "error")) "ERROR" else "ok",
    error   = if (inherits(r, "error")) conditionMessage(r) else NA_character_,
    warning = if (length(w)) paste(unique(w), collapse = " || ") else NA_character_,
    digest  = if (inherits(r, "error")) NA_real_ else tryCatch(digest(r), error = function(e) NA_real_),
    secs    = round(proc.time()[["elapsed"]] - t0, 1),
    value   = r
  )
}

res <- list()
add <- function(fit_name, call_name, r) {
  res[[length(res) + 1L]] <<- data.frame(
    fit = fit_name, call = call_name, status = r$status, error = r$error,
    warning = r$warning, digest = r$digest, secs = r$secs, stringsAsFactors = FALSE
  )
  cat(sprintf("%-9s %-38s %-5s %s\n", fit_name, call_name, r$status,
              if (r$status == "ERROR") substr(gsub("\\s+", " ", r$error), 1, 160) else ""))
}

for (fn in names(fits)) {
  f <- run(fits[[fn]]())
  add(fn, "<fit>", f)
  if (f$status == "ERROR") next
  fit <- f$value
  add(fn, "model_info", run(model_info(fit)))
  add(fn, "parameter_estimates(std.all)", run(parameter_estimates(fit, standardized = "std.all")))
  add(fn, "factor_scores(se=TRUE)", run(factor_scores(fit, se = TRUE)))
  add(fn, "factor_scores(method=EBM)", run(factor_scores(fit, method = "EBM")))
  add(fn, "lavPredict_parallel(seq)", run(lavPredict_parallel(fit, plan = "sequential", return_type = "data")))
  add(fn, "plausible_values", run(plausible_values(fit, n_draws = 2L, seed = 1, burnin = 20L, thin = 5L)))
  add(fn, "augment", run(augment(fit)))
  add(fn, "prepare(plan=none)", run(prepare(fit, plan = "none")))
  if (fn %in% c("hs_ml", "hs_mg", "mixed", "mixed_mg")) {
    idat <- run(item_data(fit, plan = "sequential", verbose = FALSE))
    add(fn, "item_data(seq)", idat)
    if (idat$status == "ok") {
      lv1 <- lavaan::lavNames(fit, "lv")[1]
      add(fn, "item_plot", run(item_plot(idat$value, latent = lv1)))
    }
  }
  add(fn, "resid_cor", run(resid_cor(fit)))
  add(fn, "resid_corrplot", run(resid_corrplot(fit)))
  add(fn, "resid_qq", run(resid_qq(fit)))
  add(fn, "resid_qq(robust)", run(resid_qq(fit, reference = "robust", n_draws = 500, seed = 1)))
  add(fn, "resid_qq(normal)", run(resid_qq(fit, reference = "normal", n_draws = 500, seed = 1)))
  add(fn, "hopper_plot", run(hopper_plot(fit)))
  add(fn, "hopper_plot(robust)", run(hopper_plot(fit, reference = "robust", n_draws = 500, seed = 1)))
  add(fn, "hopper_plot(normal)", run(hopper_plot(fit, reference = "normal", n_draws = 500, seed = 1)))
  add(fn, "resid_reference(robust)", run(resid_reference(fit, reference = "robust", n_draws = 500, seed = 1)))
  add(fn, "resid_reference(normal)", run(resid_reference(fit, reference = "normal", n_draws = 500, seed = 1)))
  add(fn, "resid_reference(robust, qq)", run(resid_reference(fit, reference = "robust", n_draws = 500, seed = 1, plot = "qq")))
  add(fn, "plot_cfa", run(plot_cfa(fit)))
}
res <- do.call(rbind, res)
res$lavaan <- as.character(utils::packageVersion("lavaan"))
saveRDS(res, out_file)
cat("\nERRORS:", sum(res$status == "ERROR"), "of", nrow(res), "calls\n")
