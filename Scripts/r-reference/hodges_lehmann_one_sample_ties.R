# R reference for the exact one-sample Hodges-Lehmann interval with ties or zeros
# (RNABrowser-h1o6, stage 2; spec section 11.6): HodgesLehmann.paired on the exact path.
# Pinned by FoxKit/Tests/FoxCoreTests/OneSampleExactTiesTests.swift.
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/hodges_lehmann_one_sample_ties.R \
#     > Scripts/r-reference/hodges_lehmann_one_sample_ties.out.txt
#
# Each row: the differences, conf.level, then wilcox.test(d, conf.int = TRUE, exact = TRUE)'s
# estimate, conf.int and attr(conf.int, "conf.level"), all %.17g. Only samples with a zero or
# a tie among |d| are kept (the untied path is Bauer's and is pinned elsewhere).
source("Scripts/r-reference/_common.R")
set_meta(method = "hodges_lehmann_one_sample_ties", r_call = "wilcox.test(d, conf.int = TRUE, exact = TRUE, conf.level = lv)")
fmt <- function(v) sprintf("%.17g", v)

H_FILE <- "FoxKit/Tests/FoxCoreTests/OneSampleExactTiesTests.swift"
swift_lines <- read_pinned_source(H_FILE, "hodges_lehmann_one_sample_ties")
case_lines <- grep("OneSampleTieCase\\(", swift_lines)
case_idx <- 0L
parse_swift_num <- function(tok) {
  if (tok == "Double.infinity") return("Inf")
  if (tok == "-Double.infinity") return("-Inf")
  tok
}

row <- function(d, lv) {
  case_idx <<- case_idx + 1L
  r <- suppressWarnings(wilcox.test(d, conf.int = TRUE, exact = TRUE, conf.level = lv))
  cat(sprintf("hl1 %s | %s %s %s %s %s\n", paste(d, collapse = ","), fmt(lv), fmt(r$estimate),
              fmt(r$conf.int[1]), fmt(r$conf.int[2]), fmt(attr(r$conf.int, "conf.level"))))
  ln <- case_lines[case_idx]
  pat <- "estimate:\\s*([^,]+),\\s*low:\\s*([^,]+),\\s*high:\\s*([^,]+),\\s*achieved:\\s*([^\\)]+)\\)"
  caps <- regmatches(swift_lines[ln], regexec(pat, swift_lines[ln], perl = TRUE))[[1]]
  stopifnot(length(caps) == 5)
  w <- sprintf("%s:%d", H_FILE, ln)
  check(w, sprintf("case[%d] estimate", case_idx), unname(r$estimate), parse_swift_num(trimws(caps[2])), kind = "exact")
  check(w, sprintf("case[%d] low", case_idx), r$conf.int[1], parse_swift_num(trimws(caps[3])), kind = "exact")
  check(w, sprintf("case[%d] high", case_idx), r$conf.int[2], parse_swift_num(trimws(caps[4])), kind = "exact")
  check(w, sprintf("case[%d] achieved", case_idx), attr(r$conf.int, "conf.level"), parse_swift_num(trimws(caps[5])), tol = 1e-12)
}
tied <- function(d) any(d == 0) || anyDuplicated(abs(d)) > 0
# Hand-picked edges: an unbounded upper end, a level reached only at the extremes, zeros.
row(c(-5, -5, 5, -2, -2), 0.95)
row(c(-5, -5, 5, -2, -2), 0.8)
row(c(-5, -5, 5, -2, -2), 0.75)
row(c(5, -5, 4, 4, 5), 0.9)
row(c(6, -1, 0), 0.6)
row(c(6, -1, 0), 0.9)
row(c(2, -4, 4, 3), 0.5)
row(c(2, -4, 4, 3), 0.6)
set.seed(20261013)
kept <- 0
while (kept < 60) {
  n <- sample(3:12, 1)
  d <- sample(-5:6, n, replace = TRUE)
  if (runif(1) < 0.3) d <- d / 2
  if (!tied(d)) next
  row(d, sample(c(0.5, 0.75, 0.8, 0.9, 0.95, 0.99), 1))
  kept <- kept + 1
}
report()
