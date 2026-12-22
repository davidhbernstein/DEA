# Rewrite comments that start with two or more hashes ("## note",
# "## -----") to start with one ("# note", "# -----"), as the tidyverse style
# guide asks. Run from the package root:
#
#   Rscript tools/restyle_comments.R R tests/testthat tools
#
# Comments are found with R's own parser (COMMENT tokens), so a "##" inside a
# string is never touched, and only the hashes at the start of a comment
# change. Idempotent: a second run changes nothing. Run it, then
# styler::style_dir(), on any branch made before the 2026-12-22 restyle before
# rebasing it onto main.

restyle_comments <- function(path) {
  lines <- readLines(path, warn = FALSE)
  pd <- utils::getParseData(parse(path, keep.source = TRUE), includeText = TRUE)
  pd <- pd[pd$token == "COMMENT" & grepl("^#{2,}", pd$text), , drop = FALSE]
  if (!nrow(pd)) {
    return(0L)
  }
  # A comment always runs to the end of its line, so it is matched as the
  # line's suffix; that avoids the parser's column positions, which count
  # bytes rather than characters on non-ASCII lines.
  for (i in seq_len(nrow(pd))) {
    ln <- pd$line1[i]
    txt <- pd$text[i]
    stopifnot(endsWith(lines[ln], txt))
    keep <- nchar(lines[ln]) - nchar(txt)
    lines[ln] <- paste0(substr(lines[ln], 1L, keep), sub("^#{2,}", "#", txt))
  }
  writeLines(lines, path)
  nrow(pd)
}

dirs <- commandArgs(TRUE)
if (!length(dirs)) dirs <- c("R", "tests/testthat", "tools")
files <- unlist(lapply(dirs, list.files,
  pattern = "\\.[Rr]$", full.names = TRUE
))
n <- vapply(files, restyle_comments, integer(1))
cat(sum(n), "comments rewritten in", sum(n > 0), "of", length(files), "files\n")
