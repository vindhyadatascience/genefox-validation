# Fisher's exact test and the chi-squared test on contingency tables (RNABrowser-327.18) vs
# stats::fisher.test and stats::chisq.test, R 4.6.1 defaults.
#
# fisher.test, 2 x 2: two-sided p = sum of the conditional (hypergeometric) probabilities of
# the tables no more probable than the observed one times (1 + 1e-7); one-sided p = phyper;
# the estimate is the conditional MLE of the odds ratio and conf.int its noncentral-
# hypergeometric inversion, both by uniroot at its default tol. Larger tables: R runs FEXACT
# (network algorithm); GeneFox enumerates every table with the observed margins, summing
# those no more probable than the observed one (FEXACT's tolerance), so the p is the same
# quantity. chisq.test: correct = TRUE applies Yates' min(0.5, |x - E|) on a 2 x 2 table only;
# the warning "Chi-squared approximation may be incorrect" fires when any expected count < 5.
# GeneFox's tables are written rows first; matrix(c(...), 2) below is columns first.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/contingency_tests.R
source("Scripts/r-reference/_common.R")
CT <- "FoxKit/Tests/FoxCoreTests/ContingencyTestsTests.swift"
G <- "Tests/GeneFoxCLITests/MCP2GlueTests.swift"
at <- function(file, line) paste0(file, ":", line)
rows <- function(...) { x <- rbind(...); dimnames(x) <- NULL; x }
fisher <- function(label, x, ...) {
  r <- fisher.test(x, ...)
  show(paste(label, "p"), r$p.value)
  if (!is.null(r$estimate)) {
    show(paste(label, "odds ratio"), unname(r$estimate))
    show(paste(label, "conf.int"), as.numeric(r$conf.int))
  }
  r
}
warned <- function(expr) {
  w <- character(0)
  value <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(value = value, warnings = w)
}
chisq <- function(label, x, ...) {
  out <- warned(chisq.test(x, ...))
  r <- out$value
  show(paste(label, "X-squared, df, p"), c(unname(r$statistic), unname(r$parameter), r$p.value))
  show(paste(label, "method"), r$method)
  show(paste(label, "warnings"), if (length(out$warnings)) out$warnings else "(none)")
  r$warned <- any(out$warnings == "Chi-squared approximation may be incorrect")
  r
}

section("2 x 2: the tea-tasting table [[3, 1], [1, 3]]")
r <- fisher("tea", rows(c(3, 1), c(1, 3)))
check(at(CT, 22), "tea p", r$p.value, "0.4857142857142856", 1e-12, "rel")
check(at(CT, 23), "tea odds ratio", unname(r$estimate), "6.4083088670057906", 1e-9, "rel")
check(at(CT, 24), "tea conf.int lower", r$conf.int[1], "0.21173291530550312", 1e-9, "rel")
check(at(CT, 25), "tea conf.int upper", r$conf.int[2], "621.93375054541684", 1e-9, "rel")

section("2 x 2: [[12, 7], [5, 20]], each alternative")
x <- rows(c(12, 7), c(5, 20))
r <- fisher("two.sided", x)
check(at(CT, 34), "two-sided p", r$p.value, "0.0053137636984818357", 1e-12, "rel")
check(at(CT, 35), "two-sided odds ratio", unname(r$estimate), "6.5145934637429592", 1e-9, "rel")
check(at(CT, 36), "two-sided conf.int lower", r$conf.int[1], "1.4955216177070185", 1e-9, "rel")
check(at(CT, 37), "two-sided conf.int upper", r$conf.int[2], "33.384943468307604", 1e-9, "rel")
r <- fisher("greater", x, alternative = "greater")
check(at(CT, 39), "greater p", r$p.value, "0.0044412456738624952", 1e-12, "rel")
check(at(CT, 40), "greater odds ratio", unname(r$estimate), "6.5145934637429592", 1e-9, "rel")
check(at(CT, 41), "greater conf.int lower", r$conf.int[1], "1.8162089965520731", 1e-9, "rel")
stopifnot(r$conf.int[2] == Inf)
r <- fisher("less", x, alternative = "less")
check(at(CT, 44), "less p", r$p.value, "0.99945924187045443", 1e-12, "rel")
check(at(CT, 45), "less conf.int lower (0)", r$conf.int[1], "0.0", kind = "exact")
check(at(CT, 46), "less conf.int upper", r$conf.int[2], "26.229955046708856", 1e-9, "rel")

section("2 x 2: the edges of the support")
r <- fisher("x at its lower limit", rows(c(0, 8), c(5, 3)))
check(at(CT, 52), "lower-limit p", r$p.value, "0.025641025641025637", 1e-12, "rel")
check(at(CT, 53), "lower-limit odds ratio (0)", unname(r$estimate), "0.0", kind = "exact")
check(at(CT, 54), "lower-limit conf.int lower (0)", r$conf.int[1], "0.0", kind = "exact")
check(at(CT, 55), "lower-limit conf.int upper", r$conf.int[2], "0.75452171703192972", 1e-9, "rel")
r <- fisher("x at its upper limit", rows(c(6, 2), c(0, 7)))
check(at(CT, 57), "upper-limit p", r$p.value, "0.0069930069930070025", 1e-12, "rel")
stopifnot(unname(r$estimate) == Inf, r$conf.int[2] == Inf)
check(at(CT, 59), "upper-limit conf.int lower", r$conf.int[1], "1.8128245052092766", 1e-9, "rel")
r <- fisher("an all-zero row", rows(c(0, 0), c(4, 6)))
check(at(CT, 62), "zero-row p", r$p.value, "1.0", kind = "exact")
check(at(CT, 63), "zero-row odds ratio (0)", unname(r$estimate), "0.0", kind = "exact")
check(at(CT, 64), "zero-row conf.int lower (0)", r$conf.int[1], "0.0", kind = "exact")
stopifnot(r$conf.int[2] == Inf)
r <- fisher("an all-zero table", rows(c(0, 0), c(0, 0)))
check(at(CT, 67), "all-zero p", r$p.value, "1.0", kind = "exact")
check(at(CT, 68), "all-zero odds ratio (0)", unname(r$estimate), "0.0", kind = "exact")

section("2 x 2: large, mirror-symmetric, and at the expected count")
r <- fisher("large", rows(c(45, 30), c(120, 300)))
check(at(CT, 74), "large p", r$p.value, "2.6828247964051118e-07", 1e-10, "rel")
check(at(CT, 75), "large odds ratio", unname(r$estimate), "3.73860643212734", 1e-9, "rel")
check(at(CT, 76), "large conf.int lower", r$conf.int[1], "2.1894854613163064", 1e-9, "rel")
check(at(CT, 77), "large conf.int upper", r$conf.int[2], "6.461227744408208", 1e-9, "rel")
r <- fisher("mirror", rows(c(2, 3), c(3, 2)))
check(at(CT, 80), "mirror p (ties kept by 1 + 1e-7)", r$p.value, "0.99999999999999989", 1e-12, "rel")
check(at(CT, 81), "mirror odds ratio", unname(r$estimate), "0.48310134728037768", 1e-9, "rel")
check(at(CT, 82), "mirror conf.int lower", r$conf.int[1], "0.019318667385232916", 1e-9, "rel")
check(at(CT, 83), "mirror conf.int upper", r$conf.int[2], "9.429711108523513", 1e-9, "rel")
r <- fisher("at the expected count", rows(c(8, 4), c(8, 4)))
check(at(CT, 86), "expected-count p", r$p.value, "1.0", kind = "exact")
check(at(CT, 87), "expected-count odds ratio (exactly 1)", unname(r$estimate), "1.0", kind = "exact")
check(at(CT, 88), "expected-count conf.int lower", r$conf.int[1], "0.13238617768923674", 1e-9, "rel")
check(at(CT, 89), "expected-count conf.int upper", r$conf.int[2], "7.5536586783810522", 1e-9, "rel")

section("2 x 2 at the expected count, where mnhyper(1) rounds off x")
n_tables <- 0; n_one <- 0
for (a in 1:12) for (b in 1:12) for (c in 1:12) for (d in 1:12) if (a * d == b * c) {
  n_tables <- n_tables + 1
  if (unname(fisher.test(rows(c(a, b), c(c, d)))$estimate) == 1) n_one <- n_one + 1
}
show("tables with cells 1..12 at their expected count", n_tables)
show("of which R's estimate is exactly 1", n_one)
stopifnot(n_one == n_tables)
r <- fisher("[[1, 1], [2, 2]]", rows(c(1, 1), c(2, 2)))
check(at(CT, 98), "[[1, 1], [2, 2]] odds ratio (exactly 1)", unname(r$estimate), "1.0", kind = "exact")
check(at(CT, 99), "[[1, 1], [2, 2]] p", r$p.value, "1.0", 1e-12, "rel")
check(at(CT, 100), "[[1, 1], [2, 2]] conf.int lower", r$conf.int[1], "0.008534045756172684", 1e-9, "rel")
check(at(CT, 101), "[[1, 1], [2, 2]] conf.int upper", r$conf.int[2], "117.17771717789284", 1e-9, "rel")
r <- fisher("[[2, 2], [3, 3]]", rows(c(2, 2), c(3, 3)))
check(at(CT, 103), "[[2, 2], [3, 3]] odds ratio (exactly 1)", unname(r$estimate), "1.0", kind = "exact")
check(at(CT, 104), "[[2, 2], [3, 3]] conf.int lower", r$conf.int[1], "0.042245609871700542", 1e-9, "rel")
check(at(CT, 105), "[[2, 2], [3, 3]] conf.int upper", r$conf.int[2], "23.671098678347626", 1e-9, "rel")

section("r x c: FEXACT's p")
r <- fisher("2 x 3", rows(c(3, 4, 0), c(1, 2, 5)))
check(at(CT, 111), "2 x 3 p", r$p.value, "0.04972804972804986", 1e-12, "rel")
stopifnot(is.null(r$estimate), is.null(r$conf.int))
r <- fisher("3 x 3", rows(c(1, 4, 3), c(2, 0, 1), c(3, 2, 2)))
check(at(CT, 115), "3 x 3 p", r$p.value, "0.51665981077745615", 1e-12, "rel")
r <- fisher("3 x 3 symmetric margins", rows(c(2, 1, 1), c(1, 2, 1), c(1, 1, 2)))
check(at(CT, 118), "symmetric 3 x 3 p (ties kept)", r$p.value, "0.99999999999999845", 1e-12, "rel")
r <- fisher("3 x 4", rows(c(5, 3, 0, 1), c(2, 4, 3, 2), c(1, 2, 6, 4)))
check(at(CT, 120), "3 x 4 p", r$p.value, "0.082083476611615955", 1e-12, "rel")
r <- fisher("4 x 3", rows(c(1, 2, 3), c(2, 0, 3), c(3, 1, 0), c(0, 4, 1)))
check(at(CT, 122), "4 x 3 p", r$p.value, "0.057775300035361001", 1e-12, "rel")
r <- fisher("3 x 3 with an all-zero row", rows(c(2, 1, 5), c(0, 0, 0), c(3, 4, 1)))
check(at(CT, 125), "zero-row 3 x 3 p", r$p.value, "0.14529914529914539", 1e-12, "rel")
r <- fisher("3 x 3, n = 96", rows(c(10, 11, 13), c(12, 8, 10), c(9, 14, 9)))
check(at(CT, 127), "n = 96 3 x 3 p", r$p.value, "0.62786918985787621", 1e-10, "rel")
# The table GeneFox refuses (more than 1,000,000 tables with its margins): R's FEXACT at the
# default workspace. Shown, not pinned: GeneFox reports no p there (ContingencyTestsTests.swift:137).
big <- matrix(20L, 5, 5)
show("5 x 5 of 20s: FEXACT", tryCatch(format(fisher.test(big)$p.value, digits = 17),
                                       error = function(e) paste("error:", conditionMessage(e))))

section("chisq.test: 2 x 2")
x <- rows(c(12, 7), c(5, 20))
r <- chisq("Yates", x)
check(at(CT, 151), "Yates X-squared", unname(r$statistic), "6.7584726522187806", 1e-12, "rel")
check(at(CT, 153), "Yates p", r$p.value, "0.0093303587451504105", 1e-10, "rel")
stopifnot(r$method == "Pearson's Chi-squared test with Yates' continuity correction", !r$warned)
check(at(CT, 156), "expected [1, 1]", r$expected[1, 1], "7.3409090909090908", 1e-14, "rel")
check(at(CT, 157), "expected [1, 2]", r$expected[1, 2], "11.659090909090908", 1e-14, "rel")
check(at(CT, 158), "expected [2, 1]", r$expected[2, 1], "9.6590909090909083", 1e-14, "rel")
check(at(CT, 159), "expected [2, 2]", r$expected[2, 2], "15.340909090909092", 1e-14, "rel")
r <- chisq("correct = FALSE", x, correct = FALSE)
check(at(CT, 162), "uncorrected X-squared", unname(r$statistic), "8.4811374842334573", 1e-12, "rel")
check(at(CT, 163), "uncorrected p", r$p.value, "0.0035884765704549005", 1e-10, "rel")
stopifnot(r$method == "Pearson's Chi-squared test")
x <- rows(c(5, 5), c(5, 6))
r <- chisq("|x - E| < 0.5 everywhere", x)
check(at(CT, 167), "small X-squared (0)", unname(r$statistic), "0.0", kind = "exact")
check(at(CT, 168), "small p (1)", r$p.value, "1.0", kind = "exact")
E <- outer(rowSums(x), colSums(x)) / sum(x)
check(at(CT, 169), "small Yates min(0.5, |x - E|)", min(0.5, abs(x - E)), "0.23809523809523814", 1e-12, "rel")
stopifnot(r$warned)
r <- chisq("large", rows(c(45, 30), c(120, 300)))
check(at(CT, 172), "large X-squared", unname(r$statistic), "26.889107142857142", 1e-12, "rel")
check(at(CT, 173), "large p", r$p.value, "2.1546987744701064e-07", 1e-10, "rel")
r <- chisq("a zero row", rows(c(0, 0), c(4, 6)))
stopifnot(is.nan(unname(r$statistic)), is.nan(r$p.value), r$method == "Pearson's Chi-squared test", r$warned)
show("zero row (ContingencyTestsTests.swift:176-180)", "X-squared NaN, p NaN, plain method, the warning")

section("chisq.test: r x c")
r <- chisq("2 x 3", rows(c(3, 4, 0), c(1, 2, 5)))
check(at(CT, 186), "2 x 3 X-squared", unname(r$statistic), "6.6294642857142865", 1e-12, "rel")
check(at(CT, 188), "2 x 3 p", r$p.value, "0.036343782215334373", 1e-10, "rel")
stopifnot(unname(r$parameter) == 2, r$warned)
r <- chisq("3 x 4", rows(c(5, 3, 0, 1), c(2, 4, 3, 2), c(1, 2, 6, 4)))
check(at(CT, 192), "3 x 4 X-squared", unname(r$statistic), "11.597985347985349", 1e-12, "rel")
check(at(CT, 194), "3 x 4 p", r$p.value, "0.071562156552666942", 1e-10, "rel")
stopifnot(unname(r$parameter) == 6)
r <- chisq("3 x 3, n = 96", rows(c(10, 11, 13), c(12, 8, 10), c(9, 14, 9)))
check(at(CT, 196), "n = 96 X-squared", unname(r$statistic), "2.6940835058363519", 1e-12, "rel")
check(at(CT, 197), "n = 96 p", r$p.value, "0.61025031941182106", 1e-10, "rel")
stopifnot(!r$warned)

section("phyper")
check(at(CT, 203), "phyper(3, 5, 25, 8, upper)", phyper(3, 5, 25, 8, lower.tail = FALSE), "0.011199528440907741", 1e-12, "rel")
check(at(CT, 204), "phyper(0, 5, 25, 8, upper)", phyper(0, 5, 25, 8, lower.tail = FALSE), "0.81520778072502198", 1e-12, "rel")
check(at(CT, 205), "phyper(-1, 2, 28, 8, upper)", phyper(-1, 2, 28, 8, lower.tail = FALSE), "1.0", kind = "exact")
check(at(CT, 206), "phyper(79, 100, 900, 200, upper)", phyper(79, 100, 900, 200, lower.tail = FALSE), "1.0000785011980384e-43", 1e-10, "rel")
check(at(CT, 207), "phyper(19, 100, 900, 200)", phyper(19, 100, 900, 200), "0.45592399985415694", 1e-12, "rel")

section("A mutation by stage: table(), complete cases, Fisher, chi-squared, BH across genes")
mutation <- c(rep("TP53 Mutant", 10), rep("TP53 WT", 15))
stage <- c(rep("Stage I", 5), rep("Stage III", 4), NA, rep("Stage I", 7), rep("Stage III", 8))
tab <- table(mutation, droplevels(factor(stage, levels = c("Stage I", "Stage II", "Stage III"))))
print(tab)
stopifnot(identical(as.vector(t(tab)), c(5L, 4L, 7L, 8L)), sum(tab) == 24)
r <- fisher("TP53 x stage", tab)
check(at(CT, 228), "TP53 p", r$p.value, "1.0", 1e-12, "rel")
check(at(CT, 230), "TP53 odds ratio", unname(r$estimate), "1.4073868714430129", 1e-9, "rel")
check(at(CT, 231), "TP53 conf.int lower", r$conf.int[1], "0.20409087521208619", 1e-9, "rel")
check(at(CT, 232), "TP53 conf.int upper", r$conf.int[2], "10.359429649867561", 1e-9, "rel")
c2 <- chisq("TP53 x stage", tab)
check(at(CT, 233), "TP53 X-squared (0)", unname(c2$statistic), "0.0", kind = "exact")
stopifnot(c2$warned)
p <- c(fisher.test(tab)$p.value,
       fisher.test(rows(c(12, 7), c(5, 20)))$p.value,
       fisher.test(rows(c(3, 4, 0), c(1, 2, 5)))$p.value)
q <- p.adjust(p, "BH")
show("BH q (TP53, PIK3CA, CDH1; KRAS untested)", q)
check(at(CT, 259), "TP53 q", q[1], "1.0", 1e-12, "rel")
check(at(CT, 261), "PIK3CA q", q[2], "0.015941291095445509", 1e-12, "rel")
check(at(CT, 262), "CDH1 q", q[3], "0.074592074592074786", 1e-12, "rel")

section("CohortExpressionRunner.factorAssociation, the builder the CLI and faces share (CohortFactorAssociationTests)")
F <- "FoxKit/Tests/FoxCoreTests/CohortFactorAssociationTests.swift"
check(at(F, 57), "runner TP53 p", r$p.value, "1.0", 1e-12, "rel")
check(at(F, 58), "runner TP53 odds ratio", unname(r$estimate), "1.4073868714430129", 1e-9, "rel")
check(at(F, 59), "runner TP53 conf.int lower", r$conf.int[1], "0.20409087521208619", 1e-9, "rel")
check(at(F, 60), "runner TP53 conf.int upper", r$conf.int[2], "10.359429649867561", 1e-9, "rel")

section("genefox tcga_expression two-factor association (MCP2GlueTests)")
check(at(G, 349), "CLI TP53 x stage p", r$p.value, "1.0", 1e-12, "rel")
check(at(G, 358), "CLI odds ratio", unname(r$estimate), "1.4073868714430129", 1e-9, "rel")
check(at(G, 359), "CLI conf.int lower", r$conf.int[1], "0.20409087521208619", 1e-9, "rel")
check(at(G, 360), "CLI conf.int upper", r$conf.int[2], "10.359429649867561", 1e-9, "rel")

report()
