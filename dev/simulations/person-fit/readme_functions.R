# Format of the tables of README.md, shared by readme_tables.R (part 1) and readme_tables_2to4.R (parts 2 to 4). Needs
# base R only.

# .054 instead of 0.054, with a sign for differences; empty if there is no number
num <- function(x, digits = 3L, sign = FALSE) {
  text <- sprintf(paste0(if (sign) "%+." else "%.", digits, "f"), round(x, digits) + 0)
  ifelse(is.na(x), "", sub("^([+-]?)0\\.", "\\1.", text))
}
in_brackets <- function(x, y, ...) paste0(num(x, ...), ifelse(is.na(x) | is.na(y), "", paste0(" (", num(y), ")")))
code  <- function(x) paste0("`", x, "`")
md <- function(x) {
  x[] <- lapply(x, as.character)                         # otherwise apply() pads whole numbers with spaces
  c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(x))),
    apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
# Data frame of a column of names and the columns of a matrix of texts
framed <- function(first, name, cells) {
  out <- data.frame(first, cells, check.names = FALSE, row.names = NULL)
  names(out)[seq_along(name)] <- name
  out
}

# Replaces the text between the comments `readme_tables: NAME` and `end NAME` in `file` by the tables, a named list of
# lines. A table without such comments is printed instead.
write_tables <- function(tables, file) {
  text <- if (file.exists(file)) readLines(file, encoding = "UTF-8") else character()
  written <- character()
  for (k in names(tables)) {
    from <- which(text == paste0("<!-- readme_tables: ", k, " -->"))
    to   <- which(text == paste0("<!-- end ", k, " -->"))
    if (!length(from) && !length(to)) {
      cat("\nTable `", k, "` has no place in README.md:\n\n", sep = "")
      writeLines(tables[[k]])
      next
    }
    if (length(from) != 1L || length(to) != 1L || to < from) {
      stop("The comments of the table '", k, "' are not a pair.", call. = FALSE)
    }
    text    <- c(text[seq_len(from)], "", tables[[k]], "", text[to:length(text)])
    written <- c(written, k)
  }
  if (length(written)) {
    con <- file(file, "wb")
    writeLines(text, con, useBytes = TRUE)
    close(con)
    cat("\nTables written to README.md:", toString(written), "\n")
  }
}
