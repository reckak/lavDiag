# Checks the tables of numbers of the review of item fit and writes the four tables of item_fit.md.
#
#   Rscript dev/research_notes/item_fit_rates.R          # checks only; exit status 1 if a check fails
#   Rscript dev/research_notes/item_fit_rates.R write    # writes the tables into item_fit.md, then checks
#
# Run it from the root of the repository; base R only. Reads from dev/research_notes/
#   item_fit_rates.csv     one row per printed number (columns: README.md, "Table of numbers")
#   item_fit_designs.csv   one row per work, statistic and variant; several values in a cell are separated by ";"
#   item_fit.md            its table "Names of the statistics" gives the family of every statistic
# and section D4 of dev/sources.md, which gives the name "Authors (year)" and the grade of every work.
# The tables stand between "<!-- item_fit_rates.R: level -->" (others, power, map) and "<!-- end -->".

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "write")) stop("The only argument is `write`.", call. = FALSE)
if (!l10n_info()[["UTF-8"]]) stop("R has to run in a UTF-8 locale.", call. = FALSE)

NOTES <- file.path("dev", "research_notes")
DOC   <- file.path(NOTES, "item_fit.md")
MAP   <- file.path("dev", "sources.md")
DASH  <- "\u2013"                                            # an empty cell
SX2   <- c("S-X2", "S-X2, score over all factors")           # versions that the others are compared with
CONDITION <- c("work", "model", "misfit", "share_misfit", "n", "items", "categories", "factors", "latent", "missing",
               "note")

# Reading -----------------------------------------------------------------------------

# The whole file as one string, so that its line ends stay as they are when it is written again
read_text <- function(path) {
  text <- readChar(path, file.size(path), useBytes = TRUE)
  Encoding(text) <- "UTF-8"
  text
}
as_lines <- function(text) strsplit(text, "\r?\n")[[1L]]
# All columns as text: labels and conditions are compared as they are written
read_table <- function(name) {
  utils::read.csv(file.path(NOTES, name), colClasses = "character", na.strings = character(), encoding = "UTF-8")
}
num      <- function(x) suppressWarnings(as.numeric(x))       # NA for "not stated", "continuous", "0;0.1"
parts    <- function(x) strsplit(x, ";", fixed = TRUE)
paste_by <- function(d, columns) do.call(paste, c(d[columns], sep = " / "))

# Lines from the first one that matches `start` to the one before the next that matches `end`
section <- function(lines, start, end) {
  from <- grep(start, lines)[1L]
  to   <- grep(end, lines)
  if (is.na(from)) character() else lines[from:min(to[to > from] - 1L, length(lines))]
}
# Column k of the Markdown table in these lines, without the header
column <- function(lines, k) {
  cells <- strsplit(grep("^\\|", lines, value = TRUE)[-(1:2)], "|", fixed = TRUE)
  trimws(vapply(cells, `[`, "", k + 1L))
}

rates   <- read_table("item_fit_rates.csv")
designs <- read_table("item_fit_designs.csv")
text    <- read_text(DOC)
doc     <- as_lines(text)

# Section D4 of the map, one row per work; `pick` takes the group in brackets from the first line that matches
d4      <- section(as_lines(read_text(MAP)), "^## D4\\.", "^## ")
entries <- unname(split(d4, cumsum(grepl("^### \\[", d4)))[-1L])
pick    <- function(p) vapply(entries, function(e) sub(p, "\\1", grep(p, e, value = TRUE, perl = TRUE)[1L], perl = TRUE), "")
works   <- data.frame(name  = pick("^### \\[.\\] (.*?) \u2014 .*"),
                      grade = pick("^- \\*\\*Relevance:\\*\\* \\**(core|context|not relevant)\\b.*"),
                      work  = pick("^- \\*\\*File:\\*\\* `sources/item_fit/(.*)\\.pdf`.*"))
relevant <- works$grade %in% c("core", "context")

# Names of the statistics: one row per name in backticks, with its family
name_lines <- section(doc, "^## Names of the statistics", "^#{1,2} ")
name_cells <- regmatches(column(name_lines, 1L), gregexpr("`[^`]+`", column(name_lines, 1L)))
known <- data.frame(name = gsub("`", "", unlist(name_cells)), family = rep(column(name_lines, 2L), lengths(name_cells)))
# A cell may hold two statistics, "infit, outfit"; PPC(x) belongs to the family of x
families <- function(statistic) lapply(strsplit(sub("^PPC\\((.*)\\)$", "\\1", statistic), ", "), function(s) {
  if (!all(s %in% known$name)) stop("not in the table of names: ", toString(setdiff(s, known$name)), call. = FALSE)
  known$family[match(s, known$name)]
})

# Tables ------------------------------------------------------------------------------

# Without the leading zero. The tiny shift rounds halves up, on every computer alike; + 0 turns -0 into 0
fmt    <- function(x, digits) sub("^(-?)0\\.", "\\1.", sprintf("%.*f", digits, round(x + 1e-9 * sign(x), digits) + 0))
signed <- function(x) sub("^\\+\\.00$", ".00", sub("^([^-])", "+\\1", fmt(x, 2L)))
median_highest <- function(x) if (length(x)) paste0(fmt(stats::median(x), 3L), " (", fmt(max(x), 3L), ")") else DASH
n_works   <- function(d) length(unique(d$work))
is_normal <- function(latent) latent %in% c("normal", "not stated")
sorted_by <- function(...) order(..., method = "radix")      # the default order of text depends on the locale
md_table  <- function(rows) {
  line <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
  c("", line(names(rows[[1L]])), paste0("|", strrep("---|", length(rows[[1L]]))), vapply(rows, line, ""), "")
}

# The rates as numbers, with version and family
prepare_rates <- function() {
  id <- c("work", "statistic", "variant")
  r  <- rates
  r$version <- designs$version[match(paste_by(r, id), paste_by(designs, id))]
  r$family  <- vapply(families(r$statistic), `[`, "", 1L)
  r$value   <- num(r$value)
  r$share   <- num(r$share_misfit)                           # NA for a mean over several shares
  r$plain   <- is_normal(r$latent) & r$missing == "none"
  r$ours    <- r$plain & num(r$items) / num(r$factors) <= 12 & num(r$n) >= 200 & num(r$n) <= 1000
  if (anyNA(r[c("version", "value", "ours")])) stop("rows without version, value, N or items", call. = FALSE)
  r
}
# The versions in the order of the lines: by family, number of works and number of cells
versions <- function(r) {
  v    <- unique(r[c("version", "family")])
  mine <- lapply(v$version, function(x) r[r$version == x, ])
  v$version[sorted_by(match(v$family, known$family), -vapply(mine, n_works, 1L), -vapply(mine, nrow, 1L), v$version)]
}

level_table <- function(r) {
  cells <- function(x, head) {
    above <- function(limit) paste(sum(x > limit), "of", length(x))
    stats::setNames(if (!length(x)) rep(DASH, 5L) else
      c(length(x), fmt(stats::median(x), 3L), fmt(max(x), 3L), above(0.075), above(0.10)),
      c(paste0(head, ": cells"), "median", "highest", "above .075", "above .10"))
  }
  plain <- r[r$outcome == "level" & r$plain, ]
  rows  <- lapply(versions(plain), function(v) {
    x <- plain[plain$version == v, ]
    c(Family = x$family[1L], Version = v, Works = n_works(x), cells(x$value[x$ours], "Scales like ours"),
      cells(x$value[!x$ours], "Larger N or longer scales"))
  })
  repeated <- duplicated(vapply(rows, `[[`, "", "Family"))   # the family stands in the first of its lines only
  rows[repeated] <- lapply(rows[repeated], replace, 1L, "")
  other <- r[r$outcome == "level" & !r$plain, ]
  other$situation <- trimws(paste(ifelse(is_normal(other$latent), "", paste("factor", other$latent)),
                                  ifelse(other$missing == "none", "", paste("missing data", other$missing))))
  rows2 <- unlist(lapply(versions(other), function(v) lapply(unique(other$situation[other$version == v]), function(s) {
    x <- other[other$version == v & other$situation == s, ]
    c(Version = v, Situation = s, Works = n_works(x), Cells = nrow(x), Median = fmt(stats::median(x$value), 3L),
      Highest = fmt(max(x$value), 3L))
  })), recursive = FALSE)
  c(paste("How often items that follow the model are rejected at .05 when no item misfits. A cell is one printed",
          "number. \"Scales like ours\" have at most 12 items per factor and N from 200 to 1,000; the columns on the",
          "right hold all other cells, also those with N below 200. Factor normal (or its distribution not stated),",
          "no missing data."),
    md_table(rows),
    "The same for a factor that is not normal and for missing data, any N and number of items:", md_table(rows2))
}

others_table <- function(r) {
  medians <- with(r[r$outcome == "level" & r$plain, ], tapply(value, version, stats::median))
  r       <- r[r$outcome == "others" & r$plain, ]
  liberal <- intersect(versions(r), names(medians)[medians > 0.10])
  r       <- r[!r$version %in% liberal, ]
  single  <- r[!is.na(r$share), ]
  groups  <- interaction(cut(single$share, c(0, 0.10, 0.20, 1),
                             c("Share up to .10", "Share above .10 to .20", "Share above .20")),
                         cut(num(single$n), c(0, 1000, Inf), c("N up to 1,000", "N above 1,000")),
                         sep = ", ", lex.order = TRUE)
  rows <- lapply(versions(single), function(v) {
    mine <- single$version == v
    c(Version = v, Works = n_works(single[mine, ]),
      vapply(split(single$value[mine], groups[mine]), median_highest, ""))
  })
  means <- r[is.na(r$share), ]
  words <- vapply(versions(means), function(v) {
    x <- means$value[means$version == v]
    paste0(v, " ", median_highest(x), " in ", length(x), " cells")
  }, "")
  c(paste0("How often items that follow the model are rejected at .05 when other items of the test misfit: median ",
           "(highest) by the share of items with misfit and N. Factor normal (or not stated), no missing data.",
           if (length(liberal)) paste0(" Left out, because their median level is above .10 even without misfit: ",
                                       paste(liberal, collapse = "; "), ".")),
    md_table(rows),
    if (length(words)) c(paste0("Not in the table are numbers that are means over several shares of items with misfit: ",
                                paste(words, collapse = "; "), "."), ""))
}

power_table <- function(r) {
  r      <- r[r$plain, ]                                     # factor normal, no missing data
  p      <- r[r$outcome == "power", ]
  key    <- paste_by(p, CONDITION)
  is_sx2 <- p$version %in% SX2
  twice  <- unique(key[is_sx2][duplicated(key[is_sx2])])
  if (length(twice)) stop("more than one number of S-X2 for ", paste(twice, collapse = "; "), call. = FALSE)
  p$sx2  <- p$value[is_sx2][match(key, key[is_sx2])]
  p      <- p[!is_sx2 & !is.na(p$sx2), ]
  # Highest level in a work. If it prints none without misfit, the items that follow the model next to items with
  # misfit have to do; such a number gets a star
  highest <- function(work, version, ours) {
    x <- r[r$work == work & r$version %in% version & r$ours == ours & r$outcome %in% c("level", "others"), ]
    if (!nrow(x)) return(list(value = NA_real_, text = DASH))
    star <- !any(x$outcome == "level")
    top  <- max(x$value[x$outcome == if (star) "others" else "level"])
    list(value = top, text = paste0(fmt(top, 3L), if (star) "\\*"))
  }
  one_table <- function(ours) {
    p     <- p[p$ours == ours, ]
    lines <- lapply(split(p, paste_by(p, c("version", "work"))), function(x) {
      diff <- round(x$value - x$sx2, 10)                     # so that .30 - .20 and .40 - .30 are the same
      a    <- highest(x$work[1L], x$version[1L], ours)
      b    <- highest(x$work[1L], SX2, ours)
      # Without one of the levels only "no" can be said
      kept <- as.character(cut(max(a$value, b$value), c(-1, 0.075, 0.10, 1), c("yes", "slightly too high", "no")))
      if (is.na(kept)) kept <- if (isTRUE(max(a$value, b$value, 0, na.rm = TRUE) > 0.10)) "no" else "not known"
      list(kept = kept, diff = stats::median(diff), row = c(
        Version = x$version[1L], Work = works$name[match(x$work[1L], works$work)], Pairs = nrow(x),
        "Higher / equal / lower" = paste(sum(diff > 0), sum(diff == 0), sum(diff < 0), sep = " / "),
        "Median difference" = signed(stats::median(diff)), "Median power" = fmt(stats::median(x$value), 2L),
        "of S-X2" = fmt(stats::median(x$sx2), 2L), "Highest level" = a$text, "of S-X2" = b$text, "Level kept" = kept))
    })
    kept <- match(vapply(lines, `[[`, "", "kept"), c("yes", "slightly too high", "no", "not known"))
    lines <- lines[sorted_by(kept, -vapply(lines, `[[`, 1, "diff"), names(lines))]
    out   <- vapply(lines, `[[`, "", "kept") == "no"         # power cannot be compared there
    named <- vapply(lines[out], function(l) l$row[c("Version", "Work")], c("", ""))
    cited <- split(sub(" \\((.*)\\)$", ", \\1", named["Work", ]), factor(named["Version", ], unique(named["Version", ])))
    c(md_table(lapply(lines[!out], `[[`, "row")),
      if (any(out)) c(paste0("Left out, because one of the two is above .10 in these scales: ",
                             paste0(names(cited), " (", vapply(cited, paste, "", collapse = "; "), ")", collapse = "; "), "."), ""))
  }
  c(paste("Power of each statistic against that of S-X2 in the same conditions of the same work, for scales like ours",
          "(at most 12 items per factor, N from 200 to 1,000). Both tables hold only conditions with a normal factor (or",
          "its distribution not stated) and without missing data; the others are in neither. Power can only be compared",
          "where both keep their level: `yes` up to .075, `slightly too high` up to .10, judged by the higher of the two",
          "highest levels. A star marks a level from items that follow the model next to items with misfit, because the",
          "work prints no level without misfit for this statistic and these scales."),
    one_table(TRUE),
    "The same for larger or smaller N and longer scales:",
    one_table(FALSE))
}

map_table <- function() {
  has <- function(col, test) vapply(parts(designs[[col]]), function(v) any(test(v), na.rm = TRUE), NA)
  in_range <- function(col, low, high) has(col, function(v) num(v) > low & num(v) <= high)
  matches  <- function(col, pattern) has(col, function(v) grepl(pattern, v))
  situations <- list(
    "Items per factor" = list("up to 5" = in_range("items_per_factor", 0, 5),
                              "6 to 12" = in_range("items_per_factor", 5, 12),
                              "more than 12" = in_range("items_per_factor", 12, Inf)),
    "N" = list("up to 300" = in_range("n", 0, 300), "301 to 1,000" = in_range("n", 300, 1000),
               "more than 1,000" = in_range("n", 1000, Inf)),
    "Answers" = list("two categories" = in_range("categories", 0, 2),
                     "three or more categories" = in_range("categories", 2, Inf),
                     "continuous" = matches("categories", "^continuous$")),
    "Structure" = list("one factor" = in_range("factors", 0, 1), "several factors" = in_range("factors", 1, Inf),
                       "several groups" = in_range("groups", 1, Inf)),
    "Factor" = list("normal" = has("latent", is_normal), "not normal" = has("latent", function(v) !is_normal(v))),
    "Data" = list("complete" = matches("missing", "^none$"),
                  "missing" = has("missing", function(v) !v %in% c("none", "not stated"))),
    "Estimator" = list("ML" = matches("estimator", "^(joint |penalized )?ML\\b"),
                       "Bayes" = matches("estimator", "^Bayes\\b"),
                       "WLSMV" = matches("estimator", "^WLSMV\\b")),
    # Not a share of 0: in one work the scale is free of misfit, but the tested item, which misfits, is not part of it
    "Items with misfit" = list("none" = matches("misfit", "^none$"), "up to 20%" = in_range("share_misfit", 0, 0.20),
                               "more than 20%" = in_range("share_misfit", 0.20, 1)),
    "p-value" = list("from a distribution, no simulation" = designs$refit == "-" & designs$reference != "none",
                     "simulated, parameters fixed" = designs$refit == "no",
                     "simulated, model fitted again" = designs$refit == "yes",
                     "none, only a size" = designs$reference == "none"))
  of_row <- families(designs$statistic)
  shown  <- setdiff(known$family[!grepl("^PPC", known$name)], DASH)
  rows   <- lapply(names(situations), function(group) lapply(names(situations[[group]]), function(s) {
    first <- s == names(situations[[group]])[1L]
    c(" " = if (first) group else "", Situation = s, vapply(shown, function(f) {
      hit <- unique(designs$work[situations[[group]][[s]] & vapply(of_row, function(x) f %in% x, NA)])
      own <- sum(grepl("^item-fit-", hit))
      paste0(if (length(hit) > own) length(hit) - own else DASH, if (own) paste0(" (", own, ")"))
    }, ""))
  }))
  c(paste("Number of works that studied a statistic of the family (columns) in the situation (lines); in brackets the",
          "number of our own simulation studies, which are not in the first number. A number in a line does not mean",
          "that the situation was combined with the others, say 5 items with N = 250. What a work does not state is",
          "not counted, except that a factor without a stated distribution counts as normal."),
    md_table(unlist(rows, recursive = FALSE)))
}

all_tables <- function() {
  r <- prepare_rates()
  lapply(list(level = level_table(r), others = others_table(r), power = power_table(r), map = map_table()),
         function(lines) c("", "", lines, ""))               # the table begins on a new line after the marker
}
# The document in three pieces: up to the end of the marker, the table, the rest from "<!-- end -->" on
split_at <- function(text, name) {
  marker <- paste0("<!-- item_fit_rates.R: ", name, " -->")
  piece  <- strsplit(text, marker, fixed = TRUE)[[1L]]
  end    <- if (length(piece) == 2L) regexpr("<!-- end -->", piece[2L], fixed = TRUE) else -1L
  if (end < 0L || grepl("<!-- item_fit_rates.R:", substr(piece[2L], 1L, end), fixed = TRUE)) {
    stop("the marker ", name, " or its end is missing or occurs twice", call. = FALSE)
  }
  list(before = paste0(piece[1L], marker), table = substr(piece[2L], 1L, end - 1L), after = substring(piece[2L], end))
}

if (length(args)) {
  tables <- all_tables()
  eol    <- if (grepl("\r\n", text, fixed = TRUE)) "\r\n" else "\n"
  for (name in names(tables)) {
    piece <- split_at(text, name)
    text  <- paste0(piece$before, paste(tables[[name]], collapse = eol), piece$after)
  }
  writeBin(charToRaw(enc2utf8(text)), DOC)
  text <- read_text(DOC)
  doc  <- as_lines(text)
}

# Checks ------------------------------------------------------------------------------

# Prints one line and the offending items. An error inside a check makes this check fail and the others go on
check <- function(what, bad) {
  bad <- tryCatch(unique(bad), error = function(e) paste("could not be checked:", conditionMessage(e)))
  cat(if (length(bad)) "FAILED  " else "ok      ", what, "\n", sep = "")
  if (length(bad)) cat(paste0("          ", utils::head(bad, 60L), "\n"), sep = "")
  if (length(bad) > 60L) cat("          and", length(bad) - 60L, "more\n")
  !length(bad)
}
# Names the lines of a CSV file where `bad` is TRUE; the header is line 1
lines_of <- function(d, bad, text) {
  file <- if ("value" %in% names(d)) "rates" else "designs"
  sprintf("%s, line %d: %s", file, which(bad) + 1L, text[bad])
}
check_columns <- function(d, expected) {
  sprintf("missing, not expected or in another place: %s", if (!identical(names(d), expected))
    toString(c(setdiff(expected, names(d)), setdiff(names(d), expected))))
}
check_cells <- function(d, columns, pattern) {
  unlist(lapply(columns, function(k) lines_of(d, !grepl(pattern, d[[k]]), paste0(k, " is '", d[[k]], "'"))))
}
check_labels <- function() {
  id  <- c("work", "statistic", "variant")
  row <- match(paste_by(rates, id), paste_by(designs, id))
  unlist(lapply(c("misfit", "latent", "missing", "estimator", "model", "n", "items", "factors", "categories", "share_misfit",
                  "replications"), function(k) {
    bad <- !is.na(row) & !mapply(function(a, b) all(a %in% b), parts(rates[[k]]), parts(designs[[k]])[row])
    sprintf("%s: %s '%s' is not in the designs", paste_by(rates, id)[bad], k, rates[[k]][bad])
  }))
}
check_names <- function() {
  used <- unlist(strsplit(unique(c(rates$statistic, designs$statistic)), ", "))
  ppc  <- grepl("^PPC\\(.*\\)$", used)
  c(sprintf("%s is not in the table of names", setdiff(sub("^PPC\\((.*)\\)$", "\\1", used), known$name)),
    sprintf("%s is in the table of names, but in none of the files",
            setdiff(known$name, c(used[!ppc], if (any(ppc)) "PPC(...)"))))
}
check_works <- function() {
  used <- unique(c(rates$work, designs$work))
  own  <- grepl("^item-fit-", used)
  c(sprintf("%s has no directory", used[own & !dir.exists(file.path("dev", "simulations", used))]),
    sprintf("%s has no entry in D4", setdiff(used[!own], works$work)),
    sprintf("%s is not relevant", intersect(used, works$work[works$grade %in% "not relevant"])))
}
check_grades <- function() {
  in_doc <- unlist(lapply(c("core", "context", "not relevant"), function(grade) {
    lines <- section(doc, paste0("^### ", sub("^(.)", "\\U\\1", grade, perl = TRUE), " \\("), "^#{1,3} ")
    # "[Authors (year)](#anchor)" counts as "Authors (year)"
    names <- sub("^\\[(.*)\\]\\(.*\\)$", "\\1", column(lines, 1L))
    if (!identical(num(sub(".*\\(([0-9]+)\\).*", "\\1", lines[1L])), as.numeric(length(names)))) {
      names <- c(names, paste0("[the number in the heading is not ", length(names), "]"))
    }
    paste0(grade, ": ", names)
  }))
  in_map <- paste0(works$grade, ": ", works$name)
  c(sprintf("only in D4: %s", setdiff(in_map, in_doc)), sprintf("only in the document: %s", setdiff(in_doc, in_map)),
    sprintf("twice: %s", c(in_doc[duplicated(in_doc)], in_map[duplicated(in_map)])),
    sprintf("entry in D4 without name, grade or file: %s", works$name[!stats::complete.cases(works)]))
}

# GitHub makes the anchor of a heading from its text; lines in code blocks are no headings
headings <- function(lines) which(grepl("^#{1,6} ", lines) & cumsum(grepl("^ *```", lines)) %% 2L == 0L)
anchor   <- function(heading) {
  x <- gsub("\\[([^]]*)\\]\\([^)]*\\)", "\\1", sub("^#+ +", "", heading))
  gsub(" ", "-", gsub("[^\\p{L}\\p{M}\\p{Nd}_ -]", "", tolower(trimws(x)), perl = TRUE))
}
anchors <- function(lines) {
  x <- anchor(lines[headings(lines)])
  n <- stats::ave(seq_along(x), x, FUN = seq_along) - 1L     # a repeated heading gets -1, -2, ...
  paste0(x, ifelse(n > 0L, paste0("-", n), ""))
}
# The lines of each breakdown, NULL if there is none or more than one
breakdowns <- function() lapply(stats::setNames(nm = works$name[relevant]), function(name) {
  from <- which(doc == paste("####", name))
  if (length(from) == 1L) doc[from:min(setdiff(headings(doc), seq_len(from)) - 1L, length(doc))]
})
check_breakdowns <- function() {
  core <- c("Title", "Question", "Statistics", "Design", "Reference", "Results", "Limits", "For lavDiag", "Checked")
  unlist(Map(function(lines, name, grade) {
    if (is.null(lines)) return(paste0(name, ": none, or more than one"))
    need  <- if (grade == "core") core else c("Title", "Checked")
    # Every label may carry an addition, "**Results, level** (Table 1):"
    form  <- paste0("^- \\*\\*", need, "\\b.*:")
    lacks <- need[!vapply(form, function(f) any(grepl(f, lines)), NA)]
    c(sprintf("%s: no line %s", name, lacks),
      if (any(grepl("^- \\*\\*Checked\\b.*not yet", lines, ignore.case = TRUE))) paste0(name, ": not yet checked"))
  }, breakdowns(), works$name[relevant], works$grade[relevant]))
}
check_breakdown_links <- function() {
  none   <- vapply(breakdowns(), is.null, NA)
  link   <- paste0("- **Breakdown:** [item_fit.md](research_notes/item_fit.md#", anchor(works$name[relevant]), ")")
  linked <- mapply(function(l, entry) any(startsWith(entry, l)), link, entries[relevant])
  sprintf("%s: %s", works$name[relevant], ifelse(none, "no breakdown to link to", "link missing or wrong"))[none | !linked]
}
# First author and year of a work that is not relevant, at most 60 characters apart, outside the table of these works
check_not_relevant <- function() {
  own   <- match(section(doc, "^### Not relevant \\(", "^#{1,3} ")[1L], doc)
  after <- headings(doc)[headings(doc) > own][1L]
  rest  <- c(paste(doc[seq_len(own)], collapse = " "), paste(doc[seq_along(doc) >= after], collapse = " "))
  unlist(lapply(works$name[works$grade %in% "not relevant"], function(name) {
    author  <- sub("(,| &| et al\\.| \\().*", "", name)
    pattern <- paste0("\\b", author, "\\b.{0,60}?\\b", sub(".*\\((.*)\\)", "\\1", name), "\\b")
    sprintf("%s: '%s'", name, unlist(regmatches(rest, gregexpr(pattern, rest, perl = TRUE))))
  }))
}
# Links to headings and files in the lines of a file
check_links <- function(lines, file) {
  lines   <- gsub("`[^`]*`", "", lines)                      # a link inside of code is none; [`code`](x) becomes [](x)
  targets <- unlist(regmatches(lines, gregexpr("\\]\\([^)]+\\)", lines)))
  targets <- unique(sub("^\\]\\(([^ )]*).*", "\\1", targets))
  targets <- targets[!grepl("^[a-z]+:", targets)]            # not the links to the web
  broken  <- vapply(targets, function(target) {
    target <- utils::URLdecode(target)
    Encoding(target) <- "UTF-8"
    path <- if (startsWith(target, "#")) file else file.path(dirname(file), sub("#.*", "", target))
    !file.exists(path) || grepl("#", target) && !sub(".*#", "", target) %in% anchors(as_lines(read_text(path)))
  }, NA)
  sprintf("%s: %s", file, targets[broken])
}
check_tables <- function() {
  tables <- all_tables()
  same   <- vapply(names(tables), function(name) {
    identical(gsub("\r\n", "\n", split_at(text, name)$table, fixed = TRUE), paste(tables[[name]], collapse = "\n"))
  }, NA)
  sprintf("%s is out of date, run the script with `write`", names(tables)[!same])
}

NUMBER  <- "[0-9]+(\\.[0-9]+)?"
ONE     <- paste0("^", NUMBER, "$")
SEVERAL <- paste0("^(", NUMBER, "|not stated|continuous)(;(", NUMBER, "|not stated|continuous))*$")
no_misfit <- rates$misfit == "none"
passed <- c(
  check("The rates have the expected columns", check_columns(rates, c(
    "work", "table", "page", "row", "col", "statistic", "variant", "outcome", "value", "model", "estimator", "misfit",
    "share_misfit", "n", "items", "categories", "factors", "latent", "missing", "replications", "note"))),
  check("The designs have the expected columns", check_columns(designs, c(
    "work", "statistic", "variant", "version", "reference", "refit", "model", "estimator", "n", "items", "factors",
    "items_per_factor", "categories", "groups", "latent", "missing", "misfit", "share_misfit", "replications", "where"))),
  check("No empty cells where there must be a value", c(
    check_cells(rates, setdiff(names(rates), c("variant", "note")), "[^ ]"),
    check_cells(designs, setdiff(names(designs), "variant"), "[^ ]"))),
  check("Numbers are numbers", c(
    check_cells(rates, c("page", "row", "col", "value", "n", "items", "factors", "replications"), ONE),
    check_cells(rates, c("share_misfit", "categories"), SEVERAL),
    check_cells(designs, c("n", "items", "factors", "items_per_factor", "categories", "groups", "share_misfit",
                           "replications"), SEVERAL))),
  check("Rates are between 0 and 1", lines_of(rates, !num(rates$value) %in% NA & num(rates$value) > 1, rates$value)),
  check("Outcomes, references and refits are known words", c(
    check_cells(rates, "outcome", "^(level|others|power|size)$"), check_cells(designs, "refit", "^(yes|no|not stated|-)$"),
    check_cells(designs, "reference", paste0("^(chi-square|scaled chi-square|weighted chi-squares|normal|gamma|simulated|",
                                             "posterior predictive|none)$")))),
  check("The share of misfit is 0 exactly if there is none", lines_of(rates, (rates$share_misfit == "0") != no_misfit,
                                                                      paste(rates$misfit, rates$share_misfit))),
  check("Rows `level` have no misfit, all others have", lines_of(rates, (rates$outcome == "level") != no_misfit,
                                                                 paste(rates$outcome, rates$misfit))),
  check("No number is twice in the rates", {
    key <- paste_by(rates, c("work", "table", "row", "col", "outcome", "statistic"))
    lines_of(rates, duplicated(key), key)
  }),
  check("No work, statistic and variant is twice in the designs", {
    key <- paste_by(designs, c("work", "statistic", "variant"))
    lines_of(designs, duplicated(key), key)
  }),
  check("Every row of the rates has a row in the designs", setdiff(paste_by(rates, c("work", "statistic", "variant")),
                                                                   paste_by(designs, c("work", "statistic", "variant")))),
  check("Labels and numbers of the rates are those of the designs", check_labels()),
  check("The statistics are those of the table of names", check_names()),
  check("Every work of the files is in D4 and relevant, or an own study", check_works()),
  check("Every work of D4 is in one table of the document, under its grade", check_grades()),
  check("Every core work has a row in the designs", setdiff(works$work[works$grade %in% "core"], designs$work)),
  check("Every core and context work has a complete breakdown", check_breakdowns()),
  check("D4 links every core and context work to its breakdown", check_breakdown_links()),
  check("No work that is not relevant is used in the document", check_not_relevant()),
  check("All links to headings and files work", c(check_links(doc, DOC), check_links(d4, MAP))),
  check("The tables in the document are up to date", check_tables()))
if (!all(passed)) quit(status = 1L)
