# The entry is read as utils::citation("lavDiag") reads it: inst/CITATION with the
# DESCRIPTION of the package as `meta`. citation() itself is not called, because under
# devtools::load_all() it looks for the DESCRIPTION in a folder called `lavDiag` next to
# the source directory. A checkout under another name (a git worktree) has none there, so
# the encoding of the file was unknown and its non-ASCII author name stopped the parser.
test_that("the citation identifies the installed release", {
  meta  <- utils::packageDescription("lavDiag")
  file  <- system.file("CITATION", package = "lavDiag")
  expect_true(nzchar(file))
  expect_identical(meta$Encoding, "UTF-8")
  entry <- utils::readCitationFile(file, meta)[[1L]]
  expect_equal(entry$note, paste("R package version", utils::packageVersion("lavDiag")))
  expect_equal(entry$title, paste("lavDiag:", meta$Title))
})

test_that("utils::citation() gives the same entry for the installed package", {
  # only where citation() finds the DESCRIPTION: the installed package (R CMD check), or a
  # source directory called `lavDiag`
  path <- find.package("lavDiag")
  skip_if_not(file.exists(file.path(dirname(path), "lavDiag", "DESCRIPTION")),
              "the package is loaded from a directory that is not called lavDiag")
  entry <- utils::citation("lavDiag")[[1L]]
  meta  <- utils::packageDescription("lavDiag")
  expect_identical(
    format(entry),
    format(utils::readCitationFile(system.file("CITATION", package = "lavDiag"), meta)[[1L]])
  )
})
