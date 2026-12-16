test_that("the citation identifies the installed release", {
  entry <- utils::citation("lavDiag")[[1L]]
  title <- utils::packageDescription("lavDiag", fields = "Title")[[1L]]
  expect_equal(entry$note, paste("R package version", utils::packageVersion("lavDiag")))
  expect_equal(entry$title, paste("lavDiag:", title))
})
