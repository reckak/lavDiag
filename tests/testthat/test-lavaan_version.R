# The minimum version of lavaan (dev/decisions.md, entry 35). Without it, R installs and
# loads lavDiag with any lavaan, and with lavaan before 0.7-3 every reference of
# hopper_plot(), resid_qq() and resid_reference() stops: lavaan::lavTech() has no
# "constraints.nullspace" there. The whole test suite passes with lavaan 0.7-4 only
# (dev/simulations/lavaan-versions/).

# Version that DESCRIPTION requires of a package in Imports; NULL if it names none.
# system.file() finds the DESCRIPTION of the source under devtools::load_all() and
# that of the installed package in R CMD check.
required_version <- function(package) {
  imports <- read.dcf(system.file("DESCRIPTION", package = "lavDiag"), fields = "Imports")[[1L]]
  entry   <- grep(paste0("^", package, "(\\s|\\(|$)"), trimws(strsplit(imports, ",")[[1L]]),
                  value = TRUE)
  stopifnot(length(entry) == 1L)
  if (!grepl(">=", entry, fixed = TRUE)) return(NULL)
  package_version(sub("^.*>=\\s*([0-9.-]+)\\s*\\).*$", "\\1", entry))
}

test_that("DESCRIPTION requires lavaan 0.7-4 or later", {
  required <- required_version("lavaan")
  expect_false(is.null(required))
  expect_true(required >= "0.7.4")
  # R enforces the requirement when the package is loaded
  expect_true(utils::packageVersion("lavaan") >= required)
  # the helper tells a requirement from none
  expect_null(required_version("mgcv"))
  expect_identical(required_version("corrplot"), package_version("0.90"))
})
