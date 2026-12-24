# Tracked summary files from the output of run_tests.R and smoke.R.
#
# Usage, from the repository root:
#   Rscript dev/simulations/lavaan-versions/summarise.R <output directory> \
#     dev/simulations/lavaan-versions/results
#     <output directory>  has one directory per version of lavaan (for example 0.6-21)
#                         with results.csv and details.rds of run_tests.R and
#                         smoke.rds of smoke.R
#
# Writes into the second directory:
#   tests.csv            one row per version: the table of the README
#   tests_<version>.csv  one row per test (results.csv of run_tests.R)
#   failures_<version>.txt  failures, errors and skips with their messages (first 600
#                        characters), and the distinct warnings with their number
#   smoke.csv            one row per call and version
#   smoke_compare.txt    every version against the newest one
args <- commandArgs(trailingOnly = TRUE)
in_dir  <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
versions <- list.dirs(in_dir, full.names = FALSE, recursive = FALSE)
versions <- versions[file.exists(file.path(in_dir, versions, "results.csv"))]
versions <- versions[order(numeric_version(gsub("-", ".", versions)))]
one_line <- function(x) gsub("\\s+", " ", x)

# -- Tests ----------------------------------------------------------------------
tests <- list()
for (v in versions) {
  df  <- utils::read.csv(file.path(in_dir, v, "results.csv"))
  det <- readRDS(file.path(in_dir, v, "details.rds"))
  utils::write.csv(df, file.path(out_dir, paste0("tests_", v, ".csv")), row.names = FALSE)

  bad <- det[det$kind %in% c("FAILURE", "ERROR"), ]
  tests[[v]] <- data.frame(
    lavaan = v,
    tests = nrow(df),
    tests_with_failure_or_error = sum(df$failed > 0 | df$error),
    failed_expectations = sum(df$failed),
    tests_with_error = sum(df$error),
    skipped_tests = sum(df$skipped),
    warnings = sum(df$warning),
    expectations_run = sum(df$nb),
    # failures and errors together, and those whose own message names the missing item
    failures_and_errors = nrow(bad),
    naming_constraints_nullspace = sum(grepl("constraints.nullspace", bad$message, fixed = TRUE))
  )

  con <- file(file.path(out_dir, paste0("failures_", v, ".txt")), open = "wt", encoding = "UTF-8")
  writeLines(sprintf("lavaan %s: %d of %d tests with a failure or an error, %d skipped\n", v,
                     tests[[v]]$tests_with_failure_or_error, nrow(df), sum(df$skipped)), con)
  by_file <- stats::aggregate(cbind(tests = 1L, with_failure_or_error = as.integer(failed > 0 | error)) ~ file,
                              df, sum)
  by_file <- by_file[by_file$with_failure_or_error > 0, ]
  for (i in seq_len(nrow(by_file))) {
    writeLines(sprintf("  %-34s %3d of %3d", by_file$file[i], by_file$with_failure_or_error[i],
                       by_file$tests[i]), con)
  }
  shown <- det[det$kind != "WARNING", ]
  shown$message <- substr(shown$message, 1, 600)
  key <- paste(shown$kind, shown$file, shown$test, shown$message, sep = "\r")
  for (k in unique(key)) {
    b <- shown[key == k, ][1, ]
    writeLines(sprintf("\n[%s x%d] %s :: %s\n%s", b$kind, sum(key == k), b$file, b$test, b$message), con)
  }
  w <- det[det$kind == "WARNING", ]
  if (nrow(w)) {
    writeLines("\n==== warnings: number and message (first 200 characters) ====", con)
    tw <- sort(table(substr(one_line(w$message), 1, 200)), decreasing = TRUE)
    for (i in seq_along(tw)) writeLines(sprintf("%4d  %s", tw[[i]], names(tw)[i]), con)
  }
  close(con)
}
tests <- do.call(rbind, tests)
utils::write.csv(tests, file.path(out_dir, "tests.csv"), row.names = FALSE)
print(tests, row.names = FALSE)

# -- Smoke runs ------------------------------------------------------------------
have <- versions[file.exists(file.path(in_dir, versions, "smoke.rds"))]
if (!length(have)) quit(save = "no")
smoke <- do.call(rbind, lapply(have, function(v) {
  x <- readRDS(file.path(in_dir, v, "smoke.rds"))
  x$lavaan <- v
  x$error <- one_line(x$error)
  x$warning <- one_line(x$warning)
  x[c("lavaan", "fit", "call", "status", "digest", "error", "warning")]
}))
utils::write.csv(smoke, file.path(out_dir, "smoke.csv"), row.names = FALSE)

newest <- have[length(have)]
smoke$key <- paste(smoke$fit, smoke$call, sep = " | ")
base <- smoke[smoke$lavaan == newest, ]
con <- file(file.path(out_dir, "smoke_compare.txt"), open = "wt", encoding = "UTF-8")
say <- function(...) writeLines(paste0(...), con)
say("Calls per version: ", nrow(base), ". With lavaan ", newest, ", ", sum(base$status == "ok"),
    " work and ", sum(base$status == "ERROR"), " stop (refusals by design, see smoke.R).")
for (v in setdiff(have, newest)) {
  m <- merge(base, smoke[smoke$lavaan == v, ], by = "key", suffixes = c(".new", ".old"))
  ok_new  <- m$status.new == "ok"
  fails   <- m[ok_new & m$status.old == "ERROR", ]
  both    <- m[ok_new & m$status.old == "ok", ]
  rel     <- abs(both$digest.old - both$digest.new) / pmax(abs(both$digest.new), 1e-12)
  differs <- both[which(rel > 1e-6), ]
  rel     <- rel[which(rel > 1e-6)]
  say("\n================ lavaan ", v, " against ", newest, " ================")
  say("Of the ", sum(ok_new), " calls that work with ", newest, ": ", nrow(fails), " stop, ",
      nrow(both), " work; of these, ", nrow(differs),
      " differ in the digest by more than 1e-6 (relative).")
  if (nrow(fails)) {
    say("\n-- calls that stop, by error message (first 170 characters)")
    msg <- substr(fails$error.old, 1, 170)
    for (u in unique(msg)) {
      say(sprintf("[%d calls] %s", sum(msg == u), u))
      say("    ", paste(fails$key[msg == u], collapse = "; "))
    }
  }
  if (nrow(differs)) {
    say("\n-- digests that differ: call, lavaan ", newest, ", lavaan ", v, ", relative difference")
    o <- order(-rel)
    for (i in o) say(sprintf("%-42s %14.8g %14.8g  %.2e", differs$key[i], differs$digest.new[i],
                             differs$digest.old[i], rel[i]))
  }
  w <- both[which(!is.na(both$warning.old) &
                    (is.na(both$warning.new) | both$warning.new != both$warning.old)), ]
  if (nrow(w)) {
    say("\n-- warnings that lavaan ", newest, " does not give (first 200 characters): number of calls")
    tw <- sort(table(substr(w$warning.old, 1, 200)), decreasing = TRUE)
    for (i in seq_along(tw)) say(sprintf("[%d] %s", tw[[i]], names(tw)[i]))
  }
}
close(con)
cat("\nsmoke: ", nrow(base), " calls per version, ", length(have), " versions\n", sep = "")
