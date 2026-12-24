# Computing time of the residual functions for a model with 30 indicators.
#
# Measures one version of the package: the source in the directory given as the first
# argument, loaded with pkgload::load_all(). One R process, no parallel workers. The README
# in this directory describes the design and the stored results.
#
# Usage, from the repository root:
#   Rscript dev/simulations/reference-timing/timing.R <package source> <output.csv>

started <- Sys.time()
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("two arguments: directory of the package source, output file")
suppressMessages(pkgload::load_all(args[1], quiet = TRUE, helpers = FALSE,
                                   attach_testthat = FALSE))
ns <- asNamespace("lavDiag")

# -- Data ----------------------------------------------------------------------------
# Three factors with ten normal indicators each, N = 500: the first dataset of a cell of
# the extended hopper plot study. The incomplete datasets lack a share of the values of
# every indicator, completely at random.
study <- new.env()
sys.source(file.path("dev", "simulations", "hopper-reference", "extended_common.R"), study)
cells <- study$ext_cells()
full  <- study$ext_gen_data(cells[cells$id == "p30_normal_null_N500", ], 1L)
model <- study$ext_model(30L)
incomplete <- function(share) {
  d <- full
  set.seed(1)
  for (v in names(d)) d[sample(nrow(d), round(share * nrow(d))), v] <- NA
  d
}
fits <- list(
  "complete"    = lavaan::cfa(model, full),
  "5% missing"  = lavaan::cfa(model, incomplete(0.05), missing = "ml"),
  "15% missing" = lavaan::cfa(model, incomplete(0.15), missing = "ml")
)
repetitions <- c("complete" = 5L, "5% missing" = 1L, "15% missing" = 1L)

# -- Calls ---------------------------------------------------------------------------
grDevices::pdf(NULL)
unavailable <- function(f) {
  function(fit) f(fit, reference = "normal", information = "observed", seed = 1)
}
calls <- list(
  resid_cor       = list("works", function(fit) ns$resid_cor(fit)),
  resid_corrplot  = list("works", function(fit) ns$resid_corrplot(fit)),
  hopper_plot     = list("works", function(fit) ns$hopper_plot(fit, reference = "robust", seed = 1)),
  resid_qq        = list("works", function(fit) ns$resid_qq(fit, reference = "robust", seed = 1)),
  resid_reference = list("works", function(fit) ns$resid_reference(fit, seed = 1)),
  # Errors. For complete data, resid_qq(reference = "normal") is available.
  resid_qq        = list("error", function(fit) {
    if (anyNA(lavaan::lavInspect(fit, "data"))) {
      ns$resid_qq(fit, reference = "normal", seed = 1)
    } else {
      unavailable(ns$resid_qq)(fit)
    }
  }),
  hopper_plot     = list("error", unavailable(ns$hopper_plot)),
  resid_reference = list("error", unavailable(ns$resid_reference))
)

measure <- function(call, fit) {
  failed <- FALSE
  time <- system.time(
    tryCatch(suppressWarnings(call(fit)), error = function(e) failed <<- TRUE)
  )[["elapsed"]]
  list(time = time, failed = failed)
}
# loads the packages that the first call needs
invisible(lapply(calls, function(x) measure(x[[2]], lavaan::cfa(
  study$ext_model(9L), study$ext_gen_data(cells[cells$id == "p09_normal_null_N200", ], 1L)
))))

# -- Measurement -----------------------------------------------------------------------
rows <- list()
for (data in names(fits)) {
  fit      <- fits[[data]]
  patterns <- if (data == "complete") 1L else nrow(lavaan::lavInspect(fit, "patterns"))
  for (i in seq_len(repetitions[[data]])) {
    for (j in seq_along(calls)) {
      m <- measure(calls[[j]][[2]], fit)
      stopifnot(m$failed == (calls[[j]][[1]] == "error"))
      rows[[length(rows) + 1L]] <- data.frame(
        data = data, patterns = patterns, call = names(calls)[j], outcome = calls[[j]][[1]],
        repetition = i, seconds = round(m$time, 2)
      )
      cat(sprintf("%-12s %-16s %-6s %7.2f s\n", data, names(calls)[j], calls[[j]][[1]], m$time))
    }
  }
}
utils::write.csv(do.call(rbind, rows), args[2], row.names = FALSE)
cat("R ", as.character(getRversion()), ", lavaan ", as.character(utils::packageVersion("lavaan")),
    "\nfrom ", format(started, "%Y-%m-%d %H:%M"), " to ", format(Sys.time(), "%H:%M"), "\n", sep = "")
