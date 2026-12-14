# R reference for FoxCore's exact Wilcoxon null distributions (RNABrowser-h1o6, stage 2):
# HodgesLehmannDistributions.rankSumCounts / signedRankCounts / sequentialLowerTail.
# Pinned by FoxKit/Tests/FoxCoreTests/WilcoxonCountTableTests.swift.
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/wilcoxon_counts.R > Scripts/r-reference/wilcoxon_counts.out.txt
#
# Counts are dwilcox(k, m, n) * choose(m + n, m) and dsignrank(k, n) * 2^n, rounded to the
# nearest integer (R's own products carry a few ulps of normalization error; the script stops
# if any is more than 1e-6 from an integer). pwilcox is printed with %.17g over the lower half,
# q = 0 ... floor(m n / 2).
source("Scripts/r-reference/_common.R")
set_meta(method = "wilcoxon_counts", r_call = "dwilcox() * choose() + dsignrank() * 2^n + pwilcox()")
fmt <- function(v) sprintf("%.17g", v)

W_FILE <- "FoxKit/Tests/FoxCoreTests/WilcoxonCountTableTests.swift"
swift_lines <- read_pinned_source(W_FILE, "wilcoxon_counts")
extract_nums <- function(s) {
  m <- gregexpr("-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", s, perl = TRUE)
  regmatches(s, m)[[1]]
}

cat("# dwilcox*choose: m n counts...\n")
rs_lines <- grep("RankSumTable\\(m:", swift_lines)
rs_idx <- 0L
for (mn in list(c(1, 1), c(2, 3), c(3, 3), c(4, 3), c(5, 4), c(6, 6), c(3, 8))) {
  rs_idx <- rs_idx + 1L
  m <- mn[1]; n <- mn[2]
  v <- dwilcox(0:(m * n), m, n) * choose(m + n, m)
  stopifnot(all(abs(v - round(v)) < 1e-6))
  rv <- round(v)
  cat(sprintf("dwilcox %d %d %s\n", m, n, paste(rv, collapse = ",")))
  ln <- rs_lines[rs_idx]
  inner <- sub(".*counts:\\s*\\[([^\\]]+)\\].*", "\\1", swift_lines[ln], perl = TRUE)
  lits <- extract_nums(inner)
  stopifnot(length(lits) == length(rv))
  for (k in seq_along(rv)) {
    check(sprintf("%s:%d", W_FILE, ln), sprintf("dwilcox(%d,%d)[%d]", m, n, k - 1L), rv[k], lits[k], kind = "exact")
  }
}
cat("# dsignrank*2^n: n counts...\n")
sr_start <- grep("static let signedRankTables", swift_lines)[1]
for (n in 1:8) {
  v <- dsignrank(0:(n * (n + 1) / 2), n) * 2^n
  stopifnot(all(abs(v - round(v)) < 1e-6))
  rv <- round(v)
  cat(sprintf("dsignrank %d %s\n", n, paste(rv, collapse = ",")))
  ln <- sr_start + n
  inner <- sub(".*\\[([^\\]]+)\\].*", "\\1", swift_lines[ln], perl = TRUE)
  lits <- extract_nums(inner)
  stopifnot(length(lits) == length(rv))
  for (k in seq_along(rv)) {
    check(sprintf("%s:%d", W_FILE, ln), sprintf("dsignrank(%d)[%d]", n, k - 1L), rv[k], lits[k], kind = "exact")
  }
}
cat("# pwilcox lower half: m n q p\n")
pw_lines <- grep("PwilcoxRow\\(m:", swift_lines)
pw_idx <- 0L
for (mn in list(c(5, 4), c(7, 5), c(10, 8), c(12, 12))) {
  pw_idx <- pw_idx + 1L
  m <- mn[1]; n <- mn[2]
  ln <- pw_lines[pw_idx]
  inner <- sub(".*lowerHalf:\\s*\\[([^\\]]+)\\].*", "\\1", swift_lines[ln], perl = TRUE)
  lits <- extract_nums(inner)
  qs <- 0:floor(m * n / 2)
  stopifnot(length(lits) == length(qs))
  for (idx in seq_along(qs)) {
    q <- qs[idx]
    val <- pwilcox(q, m, n)
    cat(sprintf("pwilcox %d %d %d %s\n", m, n, q, fmt(val)))
    check(sprintf("%s:%d", W_FILE, ln), sprintf("pwilcox(%d,%d,%d)", q, m, n), val, lits[idx], tol = 1e-15)
  }
}
report()
