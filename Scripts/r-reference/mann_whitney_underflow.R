# Mann-Whitney asymptotic p in the far tail, vs stats::wilcox.test (RNABrowser-327.23,
# StatisticalAudit F7).
#
# The old tail was `2 * (1 - pnorm(|z|))`. It cancels catastrophically: at z = 8 it is 7% out,
# and from z ~ 8.3 it returns exactly 0. GeneFox's `mannWhitney` now forms the tail with the
# regularized upper incomplete gamma (`chiSquaredSurvival`), whose continued fraction keeps
# the far tail, so a complete separation returns R's tiny positive p.
#
# This script feeds `wilcox.test(x, y, exact = FALSE)` the SAME two arms the Swift test uses,
# with the SMALLER group first. That order matters: R's two-sided form is
# `2 * min(pnorm(z), 1 - pnorm(z))`, and for `z > 0` the `1 - pnorm(z)` side rounds to 1.0 and
# the p becomes exactly 0. Measured here, the group order that keeps the tail is the one with
# the smaller values in `x`.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/mann_whitney_underflow.R
source("Scripts/r-reference/_common.R")

E <- "FoxKit/Tests/FoxCoreTests/MannWhitneyTailUnderflowTests.swift"

far_tail <- function(n) {
  x <- 1:n
  y <- 100 + (1:n)
  r <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
  sigma <- sqrt(n * n * (2 * n + 1) / 12)
  z <- (0 - n * n / 2 + 0.5) / sigma
  cat(sprintf("  %d v %d  W = %g, p = %.20e  [%s]\n", n, n, unname(r$statistic), r$p.value, r$method))
  list(p = r$p.value, z = z)
}

section("Complete separation, smaller group first (the branch that keeps the tail)")
fifty <- far_tail(50)
show("z (continuity-corrected)", fifty$z)
show("2 * (1 - pnorm(|z|)), the old form", 2 * (1 - pnorm(abs(fifty$z))))
check(paste0(E, ":52"), "asymptotic p, 50 v 50", fifty$p, "7.066071930388964e-18", 1e-6, "rel")

section("Just past the threshold: 46 v 46")
fortysix <- far_tail(46)
show("z (continuity-corrected)", fortysix$z)
check(paste0(E, ":80"), "asymptotic p, 46 v 46", fortysix$p, "1.482087240168235e-16", 1e-6, "rel")

section("The other group order: R itself collapses to zero")
x <- 100 + (1:50)
y <- 1:50
r <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
show("wilcox.test(large, small, exact = FALSE)$p.value", r$p.value)

report()
