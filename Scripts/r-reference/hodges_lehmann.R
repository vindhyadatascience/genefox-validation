# Hodges-Lehmann estimate and confidence interval vs stats::wilcox.test(conf.int = TRUE)
# (RNABrowser-327.8).
#
# R 4.6.1, conf.level = 0.95, correct = TRUE, tol.root = 1e-4, digits.rank = Inf:
#   two-sample: estimate = median(outer(x, y, "-")) (exact) or the uniroot zero of the
#     uncorrected normal statistic W(d) (asymptotic); conf.int by qwilcox inversion (untied),
#     by scanning the conditional tails at the midpoints of the sorted differences (tied), or
#     by uniroot on the continuity-corrected W(d) (asymptotic).
#   one-sample / paired: the same on the Walsh averages with qsignrank / .psignrank, and on
#     the asymptotic path R's "requested conf.level not achievable" widening of alpha.
#   attr(conf.int, "conf.level") is the level achieved.
# Exact vs asymptotic follows the test's own default (exact = NULL): both groups < 50, or
# fewer than 50 pairs; the scan-cap fixture is run with exact = FALSE, the path GeneFox's DE
# scan takes for it.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/hodges_lehmann.R
source("Scripts/r-reference/_common.R")

H <- "FoxKit/Tests/FoxCoreTests/HodgesLehmannTests.swift"
hl <- function(label, ...) {
  w <- NULL
  r <- withCallingHandlers(wilcox.test(..., conf.int = TRUE),
                           warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  cat(sprintf("  %-34s estimate = %s, conf.int = [%s, %s], level = %s  [%s]%s\n", label,
              format(unname(r$estimate), digits = 17), format(r$conf.int[1], digits = 17),
              format(r$conf.int[2], digits = 17), format(attr(r$conf.int, "conf.level"), digits = 17),
              r$method, if (is.null(w)) "" else paste0("  warning: ", paste(w, collapse = "; "))))
  list(est = unname(r$estimate), lo = r$conf.int[1], hi = r$conf.int[2],
       level = attr(r$conf.int, "conf.level"), warnings = w)
}
pin <- function(r, lines, lits, tols) {
  vals <- list(r$est, r$lo, r$hi, r$level)
  names <- c("estimate", "conf.int low", "conf.int high", "conf.level")
  for (k in seq_along(lines)) if (!is.na(lines[k]))
    check(paste0(H, ":", lines[k]), names[k], vals[[k]], lits[k], tols[k])
}

section("Two-sample exact, untied (5 v 4)")
pin(hl("x = 4..12 by 2; y = 1,3,5,7", c(4, 6, 8, 10, 12), c(1, 3, 5, 7)),
    c(58, 59, 60, 61), c("4.0", "-1.0", "9.0", "0.96825396825396826"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("Two-sample exact, 3 v 3: the whole line at level 1")
s3 <- hl("1,2,3 v 4,5,6", c(1, 2, 3), c(4, 5, 6))
check(paste0(H, ":67"), "estimate", s3$est, "-3.0", 1e-12)
check(paste0(H, ":68"), "conf.int low is -Inf", as.numeric(s3$lo == -Inf), "1", kind = "exact")
check(paste0(H, ":70"), "conf.level", s3$level, "1.0", kind = "exact")
section("Two-sample exact with ties (7 v 5)")
pin(hl("2,3,3,5,7,7,9 v 1,2,3,3,4", c(2, 3, 3, 5, 7, 7, 9), c(1, 2, 3, 3, 4)),
    c(78, 79, 80, 81), c("2.0", "0.0", "6.0", "0.96338383838383845"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("Two-sample asymptotic with ties (55 v 32)")
xa <- rep(1:5, times = c(12, 10, 11, 10, 12)); ya <- rep(1:5, times = c(9, 8, 6, 5, 4))
pin(hl("five tied values", xa, ya), c(90, 91, 92, 93),
    c("1.7363958521399456e-05", "-6.0884743175373545e-07", "1.0000110408422351", "0.95"), c(1e-12, 1e-12, 1e-12, 1e-15))
section("Two-sample asymptotic, untied (55 v 30), and the scan cap's path (30 v 25, exact = FALSE)")
pin(hl("3 * 1:55 v 5 * 1:30 + 1.5", 3 * (1:55), 5 * (1:30) + 1.5), c(99, 100, 101, NA),
    c("5.0", "-17.499957619868564", "27.499957619868567", ""), c(1e-12, 1e-9, 1e-9, 0))
pin(hl("2 * 1:30 + 0.5 v 3 * 1:25", 2 * (1:30) + 0.5, 3 * (1:25), exact = FALSE), c(106, 107, 108, NA),
    c("-7.5", "-19.499983582253563", "4.4999835822535612", ""), c(1e-12, 1e-9, 1e-9, 0))
section("Paired exact, untied (8 pairs)")
pin(hl("8 pairs", c(5.1, 3.2, 9.4, 1.7, 7.0, 2.2, 8.8, 6.1), c(1.0, 4.0, 2.5, 6.0, 3.3, 9.9, 1.1, 4.2), paired = TRUE),
    c(120, 121, 122, 123), c("1.6750000000000003", "-4.25", "5.9000000000000004", "0.9609375"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("Paired exact with ties and a zero (9 pairs)")
pin(hl("9 pairs", c(3, 5, 5, 2, 8, 4, 6, 7, 1), c(1, 5, 3, 4, 6, 4, 2, 4, 3), paired = TRUE),
    c(131, 132, 133, 134), c("1.0", "-1.0", "3.0", "0.978515625"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("Paired exact, six pairs (the smallest n GeneFox tests)")
pin(hl("6 pairs", c(1.3, 2.9, 0.4, 3.8, 2.2, 5.1), c(0.5, 1.0, 1.1, 0.2, 2.9, 1.4), paired = TRUE),
    c(140, 141, 142, 143), c("1.45", "-0.70000000000000007", "3.6999999999999997", "0.96875"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("Paired asymptotic, 52 tied pairs")
d52 <- c(rep(1, 14), rep(-1, 10), rep(2, 12), rep(-2, 9), rep(3, 7))
pin(hl("52 pairs", d52, rep(0, 52), paired = TRUE), c(151, 152, 153, NA),
    c("0.50002682422999145", "6.7036623747260466e-05", "1.0000469048979475", ""), c(1e-12, 1e-12, 1e-12, 0))
section("Paired asymptotic, requested conf.level not achievable (50 pairs, 47 equal)")
na <- hl("47 x 1, then 2, 3, 4", c(rep(1, 47), 2, 3, 4), rep(0, 50), paired = TRUE)
pin(na, c(164, 165, 166, 167), c("1.0", "1.0", "1.0", "0.79999999999999982"), c(1e-9, 1e-9, 1e-9, 1e-15))
check(paste0(H, ":168"), "warning is 'requested conf.level not achievable'",
      as.numeric(identical(na$warnings, "requested conf.level not achievable")), "1", kind = "exact")
section("tumor_vs_gtex_de_bh.R fixtures")
pin(hl("GENEA 5 v 4", c(8.1, 7.4, 9.0, 6.8, 7.9), c(mean(c(5, 6)), 6.2, 5.9, 7.0)), c(174, 175, 176, 177),
    c("1.7999999999999998", "0.40000000000000036", "3.0999999999999996", "0.96825396825396826"), c(1e-9, 1e-9, 1e-9, 1e-12))
pin(hl("GENEB 5 v 4", c(3.9, 2.9, 4.1, 3.3, 3.8), c(mean(c(3.0, 3.5)), 3.1, 2.7, 3.6)), c(179, 180, 181, NA),
    c("0.52499999999999969", "-0.35000000000000009", "1.1999999999999997", ""), c(1e-9, 1e-9, 1e-9, 0))
pin(hl("GENEC 8 v 8 tied", c(5.0, 5.0, 5.0, 5.5, 5.5, 6.0, 6.0, 6.0), c(5.0, 5.0, 5.5, 5.5, 5.5, 6.0, 6.0, 6.5)),
    c(185, 186, 187, 188), c("0.0", "-0.5", "0.5", "0.96550116550116549"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("paired_wilcoxon.R fixtures")
before <- c(10, 50, 90, 130, 170, 210, 250, 290)
pin(hl("8 pairs all +5", before + 5, before, paired = TRUE), c(197, 198, 199, 200),
    c("5.0", "5.0", "5.0", "0.99609375"), c(1e-12, 1e-12, 1e-12, 1e-12))
pin(hl("Pratt: 0,1,2,-3,4,-5,6", c(0, 1, 2, -3, 4, -5, 6), rep(0, 7), paired = TRUE), c(202, 203, 204, 205),
    c("0.75", "-2.5", "4.0", "0.953125"), c(1e-12, 1e-12, 1e-12, 1e-12))
section("A conf.level whose tail lands exactly on a quantile (1 - 8/126): qu steps up")
pin(hl("5 v 4 at 1 - 8/126", c(4, 6, 8, 10, 12), c(1, 3, 5, 7), conf.level = 1 - 8 / 126), c(NA, 242, 243, 244),
    c("", "-1.0", "9.0", "0.93650793650793651"), c(0, 1e-12, 1e-12, 1e-12))
section("qnorm (AS 241)")
check(paste0(H, ":249"), "qnorm(0.025)", qnorm(0.025), "-1.95996398454005383", 1e-15)
check(paste0(H, ":251"), "qnorm(0.1, lower.tail = FALSE)", qnorm(0.1, lower.tail = FALSE), "1.28155156554460081", 1e-15)
check(paste0(H, ":252"), "qnorm(0.4)", qnorm(0.4), "-0.25334710313579978", 1e-15)

report()
