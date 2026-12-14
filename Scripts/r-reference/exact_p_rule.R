# Exact rank-test p-values and the exact/asymptotic boundary vs stats::wilcox.test
# (RNABrowser-327.21).
#
# R 4.6.1 stats:::.wilcox_test_two_pval_exact: two-sided p = min(2 * P(W <= w), 2 * P(W >= w), 1)
#   over the conditional null of W given the observed (mid)ranks (.pwilcox/.dwilcox with z),
#   ties included. GeneFox used the tail of |W - n1 n2 / 2|, which differs when ties make
#   that null asymmetric.
# Boundary (exact = NULL): two-sample exact when n.x < 50 && n.y < 50; signed-rank exact when
#   n < 50 (pairs supplied, zeros included). GeneFox's single comparisons now use exactly this;
#   the genome-wide DE scan keeps n1 + n2 <= 50 && n1 n2 <= 625 (run here with exact = FALSE
#   where it goes asymptotic).
# Signed-rank (.wilcox_test_one_pval_exact): doubles the tail on the observed side of
#   sum(z)/2; the conditional null is symmetric, so this already equals GeneFox's rule.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/exact_p_rule.R
source("Scripts/r-reference/_common.R")

E <- "FoxKit/Tests/FoxCoreTests/ExactPValueRuleTests.swift"
wt <- function(label, ...) {
  r <- suppressWarnings(wilcox.test(...))
  cat(sprintf("  %-44s statistic = %s, p = %s  [%s]\n", label, format(unname(r$statistic)),
              format(r$p.value, digits = 17), r$method))
  r
}
abs_old_rule <- function(x, y) {
  n1 <- length(x); n2 <- length(y); r <- rank(c(x, y))
  w <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  ws <- apply(combn(n1 + n2, n1), 2, function(i) sum(r[i]) - n1 * (n1 + 1) / 2)
  mean(abs(ws - n1 * n2 / 2) >= abs(w - n1 * n2 / 2) - 1e-9)
}

section("Tied exact, 7 v 5")
a <- wt("x = 2,3,3,5,7,7,9; y = 1,2,3,3,4", c(2, 3, 3, 5, 7, 7, 9), c(1, 2, 3, 3, 4))
check(paste0(E, ":53"), "p (2 * smaller tail)", a$p.value, "0.11616161616161613", 1e-12)
show("old |W - mu| rule", abs_old_rule(c(2, 3, 3, 5, 7, 7, 9), c(1, 2, 3, 3, 4)))

section("Tied exact, 6 v 6")
b <- wt("x = 1,1,2,2,2,3; y = 2,3,3,3,4,4", c(1, 1, 2, 2, 2, 3), c(2, 3, 3, 3, 4, 4))
check(paste0(E, ":62"), "W", unname(b$statistic), "4.0", kind = "exact")
check(paste0(E, ":63"), "p", b$p.value, "0.0367965367965368", 1e-12)
show("old |W - mu| rule", abs_old_rule(c(1, 1, 2, 2, 2, 3), c(2, 3, 3, 3, 4, 4)))

section("30 v 25 untied: exact (R default) vs the scan cap's asymptotic")
x <- 2 * (1:30) + 0.5; y <- 3 * (1:25)
c1 <- wt("default", x, y)
check(paste0(E, ":72"), "W", unname(c1$statistic), "300.0", kind = "exact")
check(paste0(E, ":73"), "p (exact)", c1$p.value, "0.20975310070036751", 1e-12)
c1a <- wt("exact = FALSE", x, y, exact = FALSE)
check(paste0(E, ":76"), "p (asymptotic, scan cap)", c1a$p.value, "0.20792927248164406", 1e-6, "rel")

section("30 v 25 tied: exact conditional (R default) vs the scan cap's asymptotic")
xt <- rep(1:6, times = c(5, 5, 5, 5, 5, 5)); yt <- rep(1:5, times = c(4, 6, 5, 5, 5))
c2 <- wt("default", xt, yt)
check(paste0(E, ":85"), "W", unname(c2$statistic), "432.5", kind = "exact")
check(paste0(E, ":86"), "p (exact conditional)", c2$p.value, "0.32901124105004564", 1e-12)
c2a <- wt("exact = FALSE", xt, yt, exact = FALSE)
check(paste0(E, ":89"), "p (asymptotic, scan cap)", c2a$p.value, "0.32773442965006594", 1e-6, "rel")

section("49 v 49 tied: R default boundary")
large_tied <- wt("seven repeats of 0:6 vs 1:7", rep(0:6, each = 7), rep(1:7, each = 7))
check(paste0(E, ":tiedFortyNineVersusFortyNine"), "W", unname(large_tied$statistic), "882.0", kind = "exact")
check(paste0(E, ":tiedFortyNineVersusFortyNine"), "p", large_tied$p.value, "0.022825204715201116", 1e-15)

section("R's boundary: 49 v 10 exact, 50 v 10 asymptotic")
y10 <- (1:10) * 7.3
d1 <- wt("49 v 10", (1:49) * 1.5, y10)
check(paste0(E, ":97"), "W", unname(d1$statistic), "228.0", kind = "exact")
check(paste0(E, ":98"), "p (exact)", d1$p.value, "0.74267550625523271", 1e-12)
d2 <- wt("50 v 10", (1:50) * 1.5, y10)
check(paste0(E, ":101"), "W", unname(d2$statistic), "238.0", kind = "exact")
check(paste0(E, ":102"), "p (asymptotic, cc)", d2$p.value, "0.81956308655514765", 1e-6, "rel")

section("Signed-rank boundary: 49 pairs exact (ties, 3 zeros), 50 asymptotic")
d49 <- c(rep(1, 12), rep(-1, 8), rep(2, 10), rep(-2, 7), rep(0, 3), rep(3, 9))
s1 <- wt("49 pairs", d49, rep(0, 49), paired = TRUE)
check(paste0(E, ":115"), "V", unname(s1$statistic), "887.0", kind = "exact")
check(paste0(E, ":116"), "p (exact, Pratt)", s1$p.value, "0.0047094245070127272", 1e-12)
s2 <- wt("50 pairs", c(d49, 3), rep(0, 50), paired = TRUE)
check(paste0(E, ":123"), "V", unname(s2$statistic), "841.0", kind = "exact")
check(paste0(E, ":124"), "p (asymptotic, cc)", s2$p.value, "0.0029349254008368408", 1e-6, "rel")

report()
