# Install one version of lavaan from CRAN into a library of its own.
#
# Usage, from the repository root:
#   Rscript dev/simulations/lavaan-versions/install_lavaan.R <version> <library>
#     <version>  for example 0.6-21
#     <library>  directory for this version alone, outside the repository; created
#                if it does not exist
#
# The library must not be one that R uses already: the lavaan of the main library
# stays as it is. To use the version, start R with R_LIBS=<library>.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: install_lavaan.R <version> <library>", call. = FALSE)
version <- args[[1]]
dir.create(args[[2]], recursive = TRUE, showWarnings = FALSE)
library_dir <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
if (library_dir %in% normalizePath(.libPaths(), winslash = "/")) {
  stop("<library> is a library that R uses already; choose a directory of its own.",
       call. = FALSE)
}

# older versions are in the archive, the current one is not
file <- sprintf("lavaan_%s.tar.gz", version)
urls <- c(paste0("https://cran.r-project.org/src/contrib/Archive/lavaan/", file),
          paste0("https://cran.r-project.org/src/contrib/", file))
dest_dir <- tempfile("lavaan_src_")
dir.create(dest_dir)
dest <- file.path(dest_dir, file)
ok <- FALSE
for (u in urls) {
  ok <- tryCatch(utils::download.file(u, dest, mode = "wb", quiet = TRUE) == 0L,
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (ok) break
}
if (!ok) stop("lavaan ", version, " was not found on CRAN.", call. = FALSE)

# lavaan has no compiled code; its dependencies come from the libraries of R
utils::install.packages(dest, repos = NULL, type = "source", lib = library_dir)

# load it from the new library in a fresh process (which inherits R_LIBS)
Sys.setenv(R_LIBS = library_dir)
out <- system2(
  file.path(R.home("bin"), "Rscript"),
  c("--vanilla", "-e",
    shQuote("cat('installed lavaan', as.character(utils::packageVersion('lavaan')), '\\n')")),
  stdout = TRUE, stderr = TRUE
)
cat(out, sep = "\n")
