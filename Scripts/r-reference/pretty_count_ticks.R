# R reference for whole-number (count) axis ticks (RNABrowser-7dlq): FoxAxisScale.ticks(
# low:high:target: 5, wholeNumbersOnly: true), which the histogram's count axis and the ranked
# bar's integral axis read. Pinned by Tests/LocusTests/FoxHistogramCountAxisTests.swift
# (prettyPins), and by FoxKit/Tests/FoxCoreTests/FoxAxisScaleTests.swift for the units.
#
# The rule: p <- pretty(c(low, high)) with pretty.default's arguments (n = 5,
# high.u.bias = 1.5, u5.bias = .5 + 1.5 * high.u.bias), then the values inside [low, high]
# that are whole: p[p >= low & p <= high & p == floor(p)]. Fewer than two is a refusal
# (printed as an empty literal). R's units below one are 0.5, 0.2, 0.1, ..., each a divisor
# of one, so this is exactly stepping by max(unit, 1).
#
# The literals are read from the Swift test file (its PrettyPin(low:high:ticks:) lines), so
# R is compared with the very strings the tests pin.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/pretty_count_ticks.R
# The recorded pretty_count_ticks.out.txt was produced with a local R 4.6.1 (the pinned
# version; x86_64-apple-darwin24.6.0, see its sessionInfo) — pretty() is base R and BLAS-free.
source("Scripts/r-reference/_common.R")

O <- "Tests/LocusTests/FoxHistogramCountAxisTests.swift"
swift <- read_pinned_source(O, "pretty_count_ticks")

check_text <- function(where, what, r, literal) {
  ok <- identical(r, literal)
  .rref_rows[[length(.rref_rows) + 1]] <<- data.frame(
    where = where, what = what, literal = literal, r = r, diff = if (ok) "0" else "differs",
    tolerance = "identical()", result = if (ok) "PASS" else "FAIL", stringsAsFactors = FALSE)
  invisible(ok)
}

pattern <- 'PrettyPin\\(low: ([-0-9.]+), high: ([-0-9.]+), ticks: "([^"]*)"\\)'
lines <- grep(pattern, swift)
stopifnot(length(lines) >= 13)

section("pretty(c(low, high)), and its whole values inside the range")
for (i in lines) {
  m <- regmatches(swift[i], regexec(pattern, swift[i]))[[1]]
  low <- as.numeric(m[2]); high <- as.numeric(m[3]); literal <- m[4]
  p <- pretty(c(low, high))
  kept <- p[p >= low & p <= high & p == floor(p)]
  text <- if (length(kept) < 2) "" else paste(format(kept, scientific = FALSE, trim = TRUE), collapse = " ")
  cat(sprintf("  pretty(c(%s, %s)) = %s  ->  \"%s\"\n", m[2], m[3], paste(p, collapse = " "), text))
  check_text(sprintf("%s:%d", O, i), sprintf("ticks %s...%s", m[2], m[3]), text, literal)
}

section("pretty()'s unit, pinned in FoxAxisScaleTests (FoxAxisScale.prettyUnit)")
for (r in list(c(0, 3), c(0, 5), c(0, 12), c(0, 20), c(0, 37))) {
  p <- pretty(r)
  show(sprintf("unit of pretty(c(%g, %g))", r[1], r[2]), diff(p)[1])
}

report()
