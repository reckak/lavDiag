# Run the test suite of lavDiag with the lavaan that is first on the library path.
#
# Usage, from the repository root:
#   R_LIBS=<library> Rscript --vanilla dev/simulations/lavaan-versions/run_tests.R \
#     <source> <output directory> [filter]
#     <library>  library with the lavaan under test and with lavDiag installed from
#                <source>: parallel workers load the installed lavDiag, not the source
#     <source>   copy of the package source in a directory named lavDiag
#                (test-citation.R needs that name)
#     [filter]   optional regular expression for the test files, as in devtools::test()
#
# Output: results.csv (one row per test), details.rds and details.txt (every failure,
# error, skip and warning with its message), results.rds (the testthat object).
args <- commandArgs(trailingOnly = TRUE)
pkg    <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
outdir <- args[[2]]
filter <- if (length(args) >= 3L) args[[3]] else NULL
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("R:", R.version.string, "\n")
cat("libPaths:\n"); print(.libPaths())
cat("lavaan:", as.character(utils::packageVersion("lavaan")), "at",
    system.file(package = "lavaan"), "\n")
cat("installed lavDiag:", as.character(utils::packageVersion("lavDiag")), "at",
    system.file(package = "lavDiag"), "\n")

# what a parallel worker sees
old_plan <- future::plan(future::multisession, workers = 2)
w <- future::value(future::future(c(
  lavaan  = as.character(utils::packageVersion("lavaan")),
  lavaan_path = system.file(package = "lavaan"),
  lavDiag_path = system.file(package = "lavDiag")
)))
future::plan(old_plan)
cat("worker sees:\n"); print(w)

t0 <- Sys.time()
res <- devtools::test(pkg, filter = filter, reporter = "check", stop_on_failure = FALSE)
cat("\nelapsed minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
cat("lavaan namespace used:", as.character(getNamespaceVersion("lavaan")), "at",
    getNamespaceInfo("lavaan", "path"), "\n")

saveRDS(res, file.path(outdir, "results.rds"))
df <- as.data.frame(res)
utils::write.csv(df[, c("file", "test", "nb", "failed", "skipped", "error", "warning", "real")],
                 file.path(outdir, "results.csv"), row.names = FALSE)

# every failure, error, skip and warning with its message
det <- list()
for (tst in res) {
  for (e in tst$results) {
    kind <- if (inherits(e, "expectation_failure")) "FAILURE"
       else if (inherits(e, "expectation_error"))   "ERROR"
       else if (inherits(e, "expectation_skip"))    "SKIP"
       else if (inherits(e, "expectation_warning")) "WARNING"
       else NA_character_
    if (is.na(kind)) next
    det[[length(det) + 1L]] <- data.frame(
      file = tst$file, test = tst$test, kind = kind,
      message = conditionMessage(e), stringsAsFactors = FALSE
    )
  }
}
det <- if (length(det)) do.call(rbind, det) else
  data.frame(file = character(), test = character(), kind = character(), message = character())
saveRDS(det, file.path(outdir, "details.rds"))
con <- file(file.path(outdir, "details.txt"), open = "wt", encoding = "UTF-8")
for (i in seq_len(nrow(det))) {
  writeLines(sprintf("[%s] %s :: %s\n%s\n", det$kind[i], det$file[i], det$test[i], det$message[i]), con)
}
close(con)

cat("\nTOTALS: tests", nrow(df), "| expectations", sum(df$nb),
    "| failed", sum(df$failed), "| errors", sum(df$error),
    "| skipped", sum(df$skipped), "| warnings", sum(df$warning), "\n")
