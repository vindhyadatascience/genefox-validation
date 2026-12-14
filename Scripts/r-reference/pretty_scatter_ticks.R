# R reference for the scatter's continuous axis ticks (RNABrowser-oqzn): FoxAxisScale.ticks(
# low:high:target: 5, prettyStep: true), which FoxScatterFigure reads for its automatic axes
# after padding the data range by R's 4%. Pinned by
# FoxKit/Tests/FoxCoreTests/FoxScatterPrettyTicksTests.swift (pins). The sibling of
# pretty_count_ticks.R (RNABrowser-7dlq), which pins the whole-number (count) rule.
#
# The rule: p <- pretty(c(low, high)) with pretty.default's arguments (n = 5,
# high.u.bias = 1.5, u5.bias = .5 + 1.5 * high.u.bias), then the values inside the range:
# p[p >= low & p <= high], printed at one width (format() at R's default 7 digits, since
# _common.R sets 17). Fewer than two is a refusal (printed as an empty literal).
#
# The literals are read from the Swift test file (its ScatterTickPin(low:high:ticks:) lines),
# so R is compared with the very strings the tests pin.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/pretty_scatter_ticks.R
# The recorded pretty_scatter_ticks.out.txt was produced with a local R 4.6.1 (the pinned
# version; see its sessionInfo) — pretty() is base R and BLAS-free.
source("Scripts/r-reference/_common.R")

O <- "FoxKit/Tests/FoxCoreTests/FoxScatterPrettyTicksTests.swift"
swift <- read_pinned_source(O, "pretty_scatter_ticks")

check_text <- function(where, what, r, literal) {
  ok <- identical(r, literal)
  .rref_rows[[length(.rref_rows) + 1]] <<- data.frame(
    where = where, what = what, literal = literal, r = r, diff = if (ok) "0" else "differs",
    tolerance = "identical()", result = if (ok) "PASS" else "FAIL", stringsAsFactors = FALSE)
  invisible(ok)
}

pattern <- 'ScatterTickPin\\(low: ([-0-9.]+), high: ([-0-9.]+), ticks: "([^"]*)"\\)'
lines <- grep(pattern, swift)
stopifnot(length(lines) >= 11)

section("pretty(c(low, high)), and its values inside the range")
for (i in lines) {
  m <- regmatches(swift[i], regexec(pattern, swift[i]))[[1]]
  low <- as.numeric(m[2]); high <- as.numeric(m[3]); literal <- m[4]
  p <- pretty(c(low, high))
  kept <- p[p >= low & p <= high]
  text <- if (length(kept) < 2) "" else paste(format(kept, digits = 7, scientific = FALSE, trim = TRUE), collapse = " ")
  cat(sprintf("  pretty(c(%s, %s)) = %s  ->  \"%s\"\n", m[2], m[3], paste(p, collapse = " "), text))
  check_text(sprintf("%s:%d", O, i), sprintf("ticks %s...%s", m[2], m[3]), text, literal)
}

report()
