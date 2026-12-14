# RNABrowser-11u: paired group comparisons align by participant, first minus second.
source("Scripts/r-reference/_common.R")
stopifnot(getRversion() >= "4.6.1")
W <- "FoxKit/Tests/FoxCoreTests/PairedGroupComparisonTests.swift"
x <- c(3, 5, 5, 2, 8, 4, 6, 7, 1)
y <- c(3, 4, 2, 4, 6, 4, 3, 5, 1)
ids_x <- letters[1:9]
ids_y <- rev(ids_x)
y <- y[match(ids_x, ids_y)]
res <- wilcox.test(x, y, paired = TRUE, conf.int = TRUE)
check(W, "V", unname(res$statistic), "32", kind = "exact")
check(W, "p", res$p.value, "0.28125", 1e-12, "lt")
check(W, "HL pseudomedian", unname(res$estimate), "1", 1e-12, "lt")
check(W, "CI low", res$conf.int[1], "-1", 1e-12, "lt")
check(W, "CI high", res$conf.int[2], "3", 1e-12, "lt")
check(W, "achieved confidence", attr(res$conf.int, "conf.level"), "0.978515625", 1e-12, "lt")
d <- rep(c(1, -1, 2, -2, 3), c(14, 10, 12, 9, 7))
asym <- wilcox.test(d, rep(0, length(d)), paired = TRUE, conf.int = TRUE)
check(W, "asymptotic V", unname(asym$statistic), "938", kind = "exact")
check(W, "asymptotic p", asym$p.value, "0.020876863219058572", 0.020876863219058572 * 1e-6, "lt")
check(W, "asymptotic HL", unname(asym$estimate), "0.50002682422999145", 1e-12, "lt")
check(W, "asymptotic CI low", asym$conf.int[1], "6.7036623747260466e-05", 1e-12, "lt")
check(W, "asymptotic CI high", asym$conf.int[2], "1.0000469048979475", 1e-12, "lt")
if (report() != 0) quit(status = 1)
