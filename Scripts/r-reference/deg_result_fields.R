# Per-gene Mann-Whitney fields DEGResult keeps (RNABrowser-327.10) vs stats::wilcox.test.
#
# W = wilcox.test(g1, g2)$statistic (U for group 1); rank-biserial r = 2W/(n1 n2) - 1
# (positive when group 1 tends higher); on the asymptotic path the continuity-corrected
# z = (W - n1 n2/2 - 0.5 sign(W - n1 n2/2)) / sigma, whose two-sided normal tail is R's
# exact = FALSE p. The exact / asymptotic label follows the DE scan's cap (n1 + n2 <= 50 and
# n1 n2 <= 625), so the 30 v 25 gene is run with exact = FALSE.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/deg_result_fields.R
source("Scripts/r-reference/_common.R")
D <- "FoxKit/Tests/FoxCoreTests/DEGResultFieldsTests.swift"
fields <- function(label, x, y, ...) {
  r <- wilcox.test(x, y, ...)
  W <- unname(r$statistic); n1 <- length(x); n2 <- length(y)
  cat(sprintf("  %-28s W = %s, r = %s, p = %s  [%s]\n", label, format(W),
              format(2 * W / (n1 * n2) - 1, digits = 17), format(r$p.value, digits = 17), r$method))
  list(w = W, r = 2 * W / (n1 * n2) - 1, p = r$p.value, method = r$method, n1 = n1, n2 = n2)
}

section("tumor_vs_gtex_de_bh.R GENEA / GENEB (exact)")
a <- fields("GENEA", c(8.1, 7.4, 9.0, 6.8, 7.9), c(mean(c(5, 6)), 6.2, 5.9, 7.0))
check(paste0(D, ":42"), "GENEA W", a$w, "19.0", kind = "exact")
check(paste0(D, ":43"), "GENEA rank-biserial", a$r, "0.89999999999999991", 1e-12)
check(paste0(D, ":44"), "GENEA exact (== 1)", as.numeric(grepl("exact", a$method)), "1", kind = "exact")
b <- fields("GENEB", c(3.9, 2.9, 4.1, 3.3, 3.8), c(mean(c(3.0, 3.5)), 3.1, 2.7, 3.6))
check(paste0(D, ":46"), "GENEB W", b$w, "16.0", kind = "exact")
check(paste0(D, ":47"), "GENEB rank-biserial", b$r, "0.60000000000000009", 1e-12)

section("A 30 v 25 gene past the scan cap (exact = FALSE)")
s <- fields("SCAN", 2 * (1:30) + 0.5, 3 * (1:25), exact = FALSE)
check(paste0(D, ":54"), "SCAN W", s$w, "300.0", kind = "exact")
check(paste0(D, ":55"), "SCAN rank-biserial", s$r, "-0.19999999999999996", 1e-12)
mu <- s$n1 * s$n2 / 2
z <- (s$w - mu - 0.5 * sign(s$w - mu)) / sqrt(s$n1 * s$n2 * (s$n1 + s$n2 + 1) / 12)
show("2 * pnorm(-|z|) (equals R's p)", 2 * pnorm(-abs(z)))
stopifnot(isTRUE(all.equal(2 * pnorm(-abs(z)), s$p)))
check(paste0(D, ":56"), "SCAN continuity-corrected z", z, "-1.2592798395454896", 1e-12)

report()
