# Rank-statistic convention vs stats::wilcox.test (RNABrowser-327.11 RANK-STATISTIC-CONVENTION).
#
# GeneFox reports R's statistics: Mann-Whitney W = wilcox.test(x, y)$statistic, U for the
# FIRST group x (pairs with x > y, ties counting one half); signed-rank V =
# wilcox.test(x, y, paired = TRUE)$statistic, the sum of the ranks of the positive x - y
# differences. Before this bead GeneFox reported min(U1, U2) and min(V+, V-). Every fixture
# here has W != min or V+ != V-. p-values must not move: each p is pinned as well.
#
# R 4.6.1 defaults (exact = NULL, correct = TRUE). Two-sample: R goes exact when both groups
# have < 50 values (GeneFox: n1 + n2 <= 50 and n1 n2 <= 625), so the asymptotic fixtures are
# run with exact = FALSE, the path GeneFox takes for them.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/rank_statistic_convention.R
source("Scripts/r-reference/_common.R")

K <- "FoxKit/Tests/FoxCoreTests/RankStatisticConventionTests.swift"
wt <- function(label, ...) {
  r <- suppressWarnings(wilcox.test(...))
  cat(sprintf("  %-44s statistic = %s, p = %s  [%s]\n", label, format(unname(r$statistic)),
              format(r$p.value, digits = 17), r$method))
  r
}
u_min <- function(w, n1, n2) min(w, n1 * n2 - w)

section("Mann-Whitney exact, untied, higher group first")
a <- wt("x = 4..12 by 2, y = 1, 3, 5, 7", c(4, 6, 8, 10, 12), c(1, 3, 5, 7))
check(paste0(K, ":23"), "W (U for x)", unname(a$statistic), "17.0", kind = "exact")
check(paste0(K, ":24"), "old min(U1, U2)", u_min(unname(a$statistic), 5, 4), "3.0", kind = "exact")
check(paste0(K, ":25"), "p (exact)", a$p.value, "0.1111111111111111", 1e-15)
ar <- wt("reversed", c(1, 3, 5, 7), c(4, 6, 8, 10, 12))
check(paste0(K, ":28"), "W reversed (U for the other group)", unname(ar$statistic), "3.0", kind = "exact")

section("Mann-Whitney exact with ties (half-integer W)")
b <- wt("x = 2,3,3,5,7,7,9; y = 1,2,3,3,4", c(2, 3, 3, 5, 7, 7, 9), c(1, 2, 3, 3, 4))
check(paste0(K, ":36"), "W", unname(b$statistic), "27.5", kind = "exact")
check(paste0(K, ":37"), "old min(U1, U2)", u_min(unname(b$statistic), 7, 5), "7.5", kind = "exact")
# Since RNABrowser-327.21 GeneFox's exact tied p is R's (2 * the smaller one-sided tail); the
# |W - mu| tail it used before is shown for the record.
check(paste0(K, ":40"), "p (exact, ties; R's two-sided rule)", b$p.value, "0.11616161616161613", 1e-12)
x <- c(2, 3, 3, 5, 7, 7, 9); y <- c(1, 2, 3, 3, 4); rk <- rank(c(x, y))
ws <- apply(combn(12, 7), 2, function(i) sum(rk[i]) - 28)
show("|W - mu| tail (GeneFox's rule before RNABrowser-327.21)", mean(abs(ws - 17.5) >= abs(27.5 - 17.5) - 1e-9))

section("Mann-Whitney asymptotic, continuity-corrected (exact = FALSE)")
c1 <- wt("x = 3 * 1:55, y = 5 * 1:30 + 1.5 (untied)", 3 * (1:55), 5 * (1:30) + 1.5, exact = FALSE)
check(paste0(K, ":61"), "W", unname(c1$statistic), "875.0", kind = "exact")
check(paste0(K, ":62"), "old min(U1, U2)", u_min(unname(c1$statistic), 55, 30), "775.0", kind = "exact")
check(paste0(K, ":63"), "p", c1$p.value, "0.64896357292006912", 1e-12)
xa <- rep(c(1, 2, 3, 4, 5), times = c(8, 6, 5, 6, 9)); ya <- rep(c(1, 2, 3, 4, 5), times = c(9, 8, 6, 5, 4))
# Both groups under 50: R's default is exact (and GeneFox's since RNABrowser-327.21); the DE
# scan's cap keeps the asymptotic p.
c2e <- wt("34 v 32, five tied values (R default: exact)", xa, ya)
check(paste0(K, ":72"), "W", unname(c2e$statistic), "637.0", kind = "exact")
show("old min(U1, U2)", u_min(unname(c2e$statistic), 34, 32))
check(paste0(K, ":73"), "p (exact conditional)", c2e$p.value, "0.22725242746899976", 1e-12)
c2 <- wt("34 v 32, exact = FALSE (the scan cap's path)", xa, ya, exact = FALSE)
check(paste0(K, ":76"), "p (asymptotic, scan cap)", c2$p.value, "0.22498545747536047", 1e-12)

section("Signed-rank exact, V+ != V-")
d <- wt("8 pairs", c(5.1, 3.2, 9.4, 1.7, 7.0, 2.2, 8.8, 6.1), c(1.0, 4.0, 2.5, 6.0, 3.3, 9.9, 1.1, 4.2), paired = TRUE)
check(paste0(K, ":85"), "V = V+", unname(d$statistic), "23.0", kind = "exact")
check(paste0(K, ":86"), "V- = n(n+1)/2 - V+", 36 - unname(d$statistic), "13.0", kind = "exact")
check(paste0(K, ":87"), "p (exact)", d$p.value, "0.54687500000000011", 1e-12)

section("Signed-rank exact with ties and a zero (Pratt)")
e <- wt("9 pairs, one zero", c(3, 5, 5, 2, 8, 4, 6, 7, 1), c(1, 5, 3, 4, 6, 4, 2, 4, 3), paired = TRUE)
check(paste0(K, ":96"), "V = V+", unname(e$statistic), "32.0", kind = "exact")
check(paste0(K, ":97"), "p (exact, Pratt)", e$p.value, "0.28125", 1e-12)

section("Signed-rank asymptotic, 52 tied pairs")
d52 <- c(rep(1, 14), rep(-1, 10), rep(2, 12), rep(-2, 9), rep(3, 7))
f <- wt("52 pairs", d52, rep(0, 52), paired = TRUE)
check(paste0(K, ":107"), "V = V+", unname(f$statistic), "938.0", kind = "exact")
show("V- (= 52 * 53 / 2 - V+)", 1378 - unname(f$statistic))
check(paste0(K, ":109"), "p (normal approx, cc)", f$p.value, "0.020876863219058572", 1e-6, "rel")

report()
