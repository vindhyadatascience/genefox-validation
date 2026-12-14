# GeneSetEnrichment's direction-aware over-representation test (RNABrowser-327.18, audit
# section 3.4) vs stats::phyper and stats::fisher.test(alternative = "greater").
#
# The ranked fixture: G01..G14 score 14..1, G15 0, G16..G30 -1..-15, then G03 again at -20.
# The universe is the distinct genes (N = 30: G03's repeat dropped, kept at its first
# position). Foreground k = 8 per direction: up = the first 8 with a positive score
# (G01..G08), down = the last 8 with a negative score (G23..G30). For a set with K genes in
# the universe and x in the foreground, p = phyper(x - 1, K, N - K, k, lower.tail = FALSE) =
# fisher.test(matrix(c(x, K - x, k - x, N - K - k + x), 2), alternative = "greater")$p.value;
# the odds ratio is that test's conditional MLE and the lower end of its one-sided interval;
# expected overlap k K / N. BH (p.adjust "BH") within each direction over the sets with a gene
# in the universe (ABSENT, with none, is left out: m = 3).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/gene_set_overrepresentation.R
source("Scripts/r-reference/_common.R")
S <- "FoxKit/Tests/FoxCoreTests/GeneSetOverRepresentationTests.swift"
at <- function(line) paste0(S, ":", line)

genes <- sprintf("G%02d", 1:30)
scores <- 15 - (1:30)
ranked <- data.frame(symbol = c(genes, "G03"), score = c(scores, -20))
universe <- ranked[!duplicated(ranked$symbol), ]
N <- nrow(universe)
k <- 8
up <- head(universe$symbol[universe$score > 0], k)
down <- tail(universe$symbol[universe$score < 0], k)
show("N", N)
show("up foreground", up)
show("down foreground", down)
stopifnot(N == 30, identical(up, sprintf("G%02d", 1:8)), identical(down, sprintf("G%02d", 23:30)))

sets <- list(
  UPSET = c("G01", "G02", "G04", "G07", "G20", "NOTINLIST"),
  DOWNSET = c("G30", "G29", "G27", "G25", "G03"),
  MIXED = c("G10", "G21"),
  ABSENT = c("X1", "X2"))
ora <- function(set, foreground) {
  inU <- intersect(set, universe$symbol)
  K <- length(inU)
  if (K == 0) return(NULL)
  x <- length(intersect(foreground, inU))
  f <- fisher.test(matrix(c(x, K - x, k - x, N - K - k + x), 2), alternative = "greater")
  p <- phyper(x - 1, K, N - K, k, lower.tail = FALSE)
  stopifnot(isTRUE(all.equal(p, f$p.value, tolerance = 1e-14)))
  list(K = K, x = x, p = p, or = unname(f$estimate), lower = f$conf.int[1], expected = k * K / N)
}
res_up <- lapply(sets, ora, foreground = up)
res_down <- lapply(sets, ora, foreground = down)
tested <- names(sets)[!vapply(res_up, is.null, logical(1))]
show("tested sets (ABSENT left out)", tested)
q_up <- setNames(p.adjust(sapply(res_up[tested], `[[`, "p"), "BH"), tested)
q_down <- setNames(p.adjust(sapply(res_down[tested], `[[`, "p"), "BH"), tested)
for (s in tested) {
  show(paste(s, "up: K, x, p, OR, lower, expected, q"), c(unlist(res_up[[s]]), q_up[[s]]))
  show(paste(s, "down: K, x, p, OR, lower, expected, q"), c(unlist(res_down[[s]]), q_down[[s]]))
}

section("UPSET among the up genes")
u <- res_up$UPSET
stopifnot(u$K == 5, u$x == 4)
check(at(66), "UPSET up expected overlap", u$expected, "1.3333333333333333", 1e-15, "rel")
check(at(67), "UPSET up p", u$p, "0.011199528440907741", 1e-12, "rel")
check(at(68), "UPSET up odds ratio", u$or, "18.060797371323126", 1e-9, "rel")
check(at(69), "UPSET up one-sided lower bound", u$lower, "1.846157421175445", 1e-9, "rel")
check(at(70), "UPSET up BH q", q_up[["UPSET"]], "0.033598585322723223", 1e-12, "rel")
d <- res_down$UPSET
check(at(73), "UPSET down p", d$p, "1.0", kind = "exact")
check(at(74), "UPSET down odds ratio (0)", d$or, "0.0", kind = "exact")

section("DOWNSET among the down genes (and the wrong tail)")
d <- res_down$DOWNSET
stopifnot(d$x == 4)
check(at(88), "DOWNSET down p", d$p, "0.011199528440907741", 1e-12, "rel")
check(at(89), "DOWNSET down odds ratio", d$or, "18.060797371323126", 1e-9, "rel")
check(at(90), "DOWNSET down BH q", q_down[["DOWNSET"]], "0.033598585322723223", 1e-12, "rel")
u <- res_up$DOWNSET
stopifnot(u$x == 1)
check(at(95), "DOWNSET up p", u$p, "0.81520778072502198", 1e-12, "rel")
check(at(96), "DOWNSET up odds ratio", u$or, "0.65169694400952827", 1e-9, "rel")
check(at(97), "DOWNSET up one-sided lower bound", u$lower, "0.023264680982164675", 1e-9, "rel")
check(at(98), "DOWNSET up BH q", q_up[["DOWNSET"]], "1.0", kind = "exact")
# The pre-fix test on this fixture: the undirected top-8 upper tail over the raw 31 entries.
show("old: DOWNSET top-8 upper tail, N = 31", phyper(1 - 1, 5, 31 - 5, 8, lower.tail = FALSE))

section("MIXED, and the family size")
m <- res_up$MIXED
check(at(111), "MIXED up p", m$p, "1.0", kind = "exact")
check(at(112), "MIXED up BH q", q_up[["MIXED"]], "1.0", kind = "exact")
check(at(113), "MIXED expected overlap", m$expected, "0.53333333333333333", 1e-15, "rel")
show("q with ABSENT wrongly at p = 1 (m = 4)", p.adjust(c(sapply(res_up[tested], `[[`, "p"), 1), "BH"))

section("foregroundSize 20: each foreground stops at its sign (14 up, 15 down; G15 at 0 in neither)")
up20 <- head(universe$symbol[universe$score > 0], 20)
down20 <- tail(universe$symbol[universe$score < 0], 20)
stopifnot(length(up20) == 14, length(down20) == 15)
k <- 14
u <- ora(sets$UPSET, up20)
stopifnot(u$x == 4)
check(at(130), "UPSET up p, k = 14", u$p, "0.12643678160919547", 1e-12, "rel")
check(at(131), "UPSET up odds ratio, k = 14", u$or, "5.6612516534178878", 1e-9, "rel")
k <- 15
d <- ora(sets$DOWNSET, down20)
stopifnot(d$x == 4)
check(at(135), "DOWNSET down p, k = 15", d$p, "0.1647509578544061", 1e-12, "rel")
check(at(136), "DOWNSET down odds ratio, k = 15", d$or, "4.8370074878156402", 1e-9, "rel")

section("hypergeometricUpperTail")
check(at(149), "phyper(79, 100, 900, 200, upper)", phyper(79, 100, 900, 200, lower.tail = FALSE), "1.0000785011980384e-43", 1e-10, "rel")

report()
