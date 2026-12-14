# Paired Wilcoxon signed-rank test vs stats::wilcox.test(x, y, paired = TRUE).
#
# R call: wilcox.test(x, y, paired = TRUE)  with R 4.6.1's defaults, exact = NULL and
#   correct = TRUE, which is what every pinned literal was taken from. Under those defaults
#   R 4.6.x computes the EXACT (conditional) null distribution when fewer than 50 pairs are
#   supplied (zeros included in that count), INCLUDING when there are ties or zero
#   differences (new in R 4.6.0: "wilcox.test() can now perform exact (conditional)
#   inference in case of ties"); with zeros on that path the zero differences are ranked
#   with the rest and then dropped (Pratt). With 50 or more pairs it uses the normal
#   approximation with the tie-corrected variance and the continuity correction
#   (correct = TRUE), after discarding zero differences (Wilcoxon).
#   NOTE: R < 4.6 does NOT reproduce the exact-with-ties values below (it fell back to the
#   normal approximation with a warning), and R 4.6.1 fixed a bug in the exact = FALSE,
#   integer-correct p-value; pin R 4.6.1.
# R reports V = the sum of the positive ranks, and since RNABrowser-327.11 so does
#   GeneFox's `w` (it was the smaller signed-rank sum; the two-sided p is the same either way).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/paired_wilcoxon.R
source("Scripts/r-reference/_common.R")

W <- "FoxKit/Tests/FoxCoreTests/WilcoxonSignedRankTests.swift"
run <- function(label, x, y, ...) {
  r <- suppressWarnings(wilcox.test(x, y, paired = TRUE, ...))
  cat(sprintf("  %-40s V = %s, p = %s  [%s]\n", label, format(unname(r$statistic)),
              format(r$p.value, digits = 17), r$method))
  r
}

section("Eight pairs, all +5 (smallCohortsUseTheExactDistribution, and pairedDesignTest)")
before <- c(10, 50, 90, 130, 170, 210, 250, 290)
after <- before + 5
r1 <- run("default (exact = NULL, correct = TRUE)", after, before)
r1a <- run("exact = FALSE, correct = TRUE", after, before, exact = FALSE)
check(paste0(W, ":187"), "p (exact)", r1$p.value, "0.0078125", 1e-15, "lt")
check(paste0(W, ":186 (comment)"), "V", unname(r1$statistic), "36", kind = "exact")
check(paste0(W, ":26"), "V (GeneFox w since RNABrowser-327.11, detectsAConsistentShift...)", unname(r1$statistic), "36.0", kind = "exact")
# The test asserts GeneFox's p is MORE than 1e-4 away from the asymptotic answer for this
# fixture, now pinned as R's value 0.0059620785320937 (qa/r-reference-scripts 647ec924):
check(paste0(W, ":192"), "asymptotic p", r1a$p.value, "0.0059620785320937", 1e-12, "abs")
# RESOLVED (RNABrowser-8rb, 647ec924): the test first pinned 0.001398, which is what the normal
# approximation gives if the tie term is divided by 24 instead of 48 (shown below); R 4.6.1 and
# FoxCore's own asymptotic path (Statistics.swift, sum(t^3 - t) / 48) both give 0.005962. With
# R's value pinned, |exact p - asymptotic p| > 1e-4 now discriminates the paths as intended.
n8 <- 8; v8 <- n8 * (n8 + 1) * (2 * n8 + 1) / 24
show("normal approx, cc, tie term / 48 (R, FoxCore)", 2 * pnorm(-(36 - 18 - 0.5) / sqrt(v8 - (8^3 - 8) / 48)))
show("normal approx, cc, tie term / 24 (the old, wrong 0.001398)", 2 * pnorm(-(36 - 18 - 0.5) / sqrt(v8 - (8^3 - 8) / 24)))
show("|exact p - asymptotic p| (test requires > 1e-4)", abs(r1$p.value - r1a$p.value))
# pairedDesignTest: tumour = 1..8 + 5, normal = 1..8 (the four tumour-only units never reach the test).
r1b <- run("pairedDesignTest's eight pairs", (1:8) + 5, 1:8)
check(paste0(W, ":514"), "p (exact)", r1b$p.value, "0.0078125", 1e-15, "lt")

section("Pratt on the exact path (zeroDifferencesFollowPrattOnTheExactPath)")
r2 <- run("d = 0, 1, 2, -3, 4, -5, 6", c(0, 1, 2, -3, 4, -5, 6), rep(0, 7))
check(paste0(W, ":275"), "V (GeneFox w since RNABrowser-327.11)", unname(r2$statistic), "17.0", kind = "exact")
check(paste0(W, ":278"), "p (exact, Pratt)", r2$p.value, "0.625", 1e-15, "lt")

section("52 heavily tied pairs, asymptotic (tieCorrectedAsymptoticMatchesR)")
d52 <- c(rep(1, 14), rep(-1, 10), rep(2, 12), rep(-2, 9), rep(3, 7))
r3 <- run("52 pairs", d52, rep(0, 52))
check(paste0(W, ":300 (comment)"), "V", unname(r3$statistic), "938", kind = "exact")
check(paste0(W, ":310"), "p (normal approx, cc)", r3$p.value, "0.020876863219058572", 1e-6, "rel")

section("The exact / asymptotic boundary (theExactBoundaryIsWhereItSaysItIs)")
d50 <- c(1:25, -(1:25)); d50[1] <- 40
r4 <- run("49 pairs (exact)", d50[1:49], rep(0, 49))
check(paste0(W, ":327 (comment)"), "V", unname(r4$statistic), "660.5", kind = "exact")
check(paste0(W, ":328"), "p (exact, ties)", r4$p.value, "0.63761951430534225", 1e-12, "lt")
r5 <- run("50 pairs (asymptotic)", d50, rep(0, 50))
check(paste0(W, ":334 (comment)"), "V", unname(r5$statistic), "662", kind = "exact")
check(paste0(W, ":336"), "p (normal approx, cc)", r5$p.value, "0.81676242597256854", 1e-6, "rel")

section("Supplied pairs decide the boundary (theBoundaryCountsSuppliedPairs)")
d51 <- c(d50[1:48], 0, 0, 0)
r6 <- run("48 non-zero + 3 zero = 51 supplied", d51, rep(0, 51))
check(paste0(W, ":364 (comment)"), "V", unname(r6$statistic), "658", kind = "exact")
check(paste0(W, ":365"), "p (normal approx, cc)", r6$p.value, "0.47588720767737369", 1e-6, "rel")

report()
