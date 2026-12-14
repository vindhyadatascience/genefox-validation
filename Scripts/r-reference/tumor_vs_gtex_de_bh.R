# Differential expression: GeneFox's per-gene Mann-Whitney (Wilcoxon rank-sum) test,
# Benjamini-Hochberg q-values and log2 fold change vs base R.
#
# Test statistic. FoxCore's DifferentialExpression.compute uses Statistics.mannWhitney: the
# two-sided Wilcoxon rank-sum / Mann-Whitney U test, with the EXACT (conditional, ties
# allowed) null distribution when n1 + n2 <= 50 and n1 * n2 <= 625, else the tie- and
# continuity-corrected normal approximation. Every fixture here is on the exact side, so:
#   R call: wilcox.test(g1, g2, exact = TRUE)   (two-sided; correct= does not apply when exact)
#   R 4.6.x computes the exact conditional distribution WITH ties (new in R 4.6.0); R < 4.6
#   would fall back to the normal approximation for the tied genes.
# q-values: p.adjust(p, method = "BH") over the WHOLE requested panel, with any gene that
#   could not be tested (unresolved, too few values) kept in the family at p = 1.
# Effect on log2 input (TOIL log2(TPM + 0.001), and the emitter's log2 fixture):
#   log2FC = mean(g1) - mean(g2).
# Tumour-vs-GTEx: a GTEx donor with two samples of the tissue contributes their MEAN
#   (the runner averages repeat donor samples), so gA's first value is mean(c(5, 6)).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/tumor_vs_gtex_de_bh.R
source("Scripts/r-reference/_common.R")
D <- "FoxKit/Tests/FoxCoreTests/DifferentialExpressionRunnerTests.swift"

mw <- function(x, y) {
  r <- wilcox.test(x, y, exact = TRUE)
  cat(sprintf("  W = %s, p = %s  [%s]\n", format(unname(r$statistic)),
              format(r$p.value, digits = 17), r$method))
  r$p.value
}

section("Panel minimum, 3 v 3 (tumorVsNormalRunsAtThePanelMinimum)")
p01 <- mw(c(5, 6, 7), c(1, 2, 3))
check(paste0(D, ":481"), "GENEA p", p01, "0.10000000000000001", 1e-12, "lt")

section("Tumour v GTEx, 5 v 4 with a repeat donor averaged (tumorVsNormalAgreesWithR)")
tA <- c(8.1, 7.4, 9.0, 6.8, 7.9); gA <- c(mean(c(5, 6)), 6.2, 5.9, 7.0)
tB <- c(3.9, 2.9, 4.1, 3.3, 3.8); gB <- c(mean(c(3.0, 3.5)), 3.1, 2.7, 3.6)
pA <- mw(tA, gA); pB <- mw(tB, gB)
q <- p.adjust(c(pA, pB, 1), "BH")   # GENEC is unresolved and kept in the family at p = 1
show("BH q (GENEA, GENEB, GENEC)", q)
check(paste0(D, ":600"), "GENEA p", pA, "0.031746031746031744", 1e-12, "lt")
check(paste0(D, ":601"), "GENEB p", pB, "0.19047619047619047", 1e-12, "lt")
check(paste0(D, ":602"), "GENEA q (BH, m = 3)", q[1], "0.095238095238095233", 1e-12, "lt")
check(paste0(D, ":603"), "GENEB q (BH, m = 3)", q[2], "0.2857142857142857", 1e-12, "lt")
check(paste0(D, ":604"), "GENEA log2FC", mean(tA) - mean(gA), "1.6899999999999995", 1e-12, "lt")
check(paste0(D, ":605"), "GENEB log2FC", mean(tB) - mean(gB), "0.43749999999999956", 1e-12, "lt")

section("DifferentialExpressionScriptEmitterTests fixture: five genes, 8 v 8 (Tests/LocusTests)")
g1 <- list(
  GENEA = c(7.1, 7.4, 7.9, 8.2, 8.5, 8.8, 9.1, 9.4),
  GENEB = c(3.2, 3.5, 3.1, 3.8, 3.4, 3.6, 3.3, 3.7),
  GENEC = c(5.0, 5.0, 5.0, 5.5, 5.5, 6.0, 6.0, 6.0),
  GENED = c(2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0),
  GENEE = c(4.4, 4.6, 4.5, 4.7, 4.3, 4.8, 4.2, 4.9))
g2 <- list(
  GENEA = c(5.1, 5.3, 5.6, 5.9, 6.2, 6.4, 6.7, 7.0),
  GENEB = c(3.0, 3.3, 2.9, 3.6, 3.2, 3.4, 3.1, 3.5),
  GENEC = c(5.0, 5.0, 5.5, 5.5, 5.5, 6.0, 6.0, 6.5),
  GENED = c(1.0, 3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 15.0),
  GENEE = c(4.5, 4.4, 4.6, 4.3, 4.7, 4.2, 4.8, 4.1))
p5 <- sapply(names(g1), function(g) { cat(" ", g, ""); mw(g1[[g]], g2[[g]]) })
q5 <- p.adjust(p5, "BH")
fc5 <- sapply(names(g1), function(g) mean(g1[[g]]) - mean(g2[[g]]))
print(data.frame(log2FC = fc5, p = format(p5, digits = 17), q = format(q5, digits = 17)))
E <- "Tests/LocusTests/DifferentialExpressionScriptEmitterTests.swift"
check(paste0(E, ":73"), "GENEA p", p5[["GENEA"]], "0.0001554002", 1e-10, "lt")
check(paste0(E, ":74"), "GENEA q (BH, m = 5)", q5[["GENEA"]], "0.0007770008", 1e-10, "lt")
check(paste0(E, ":75"), "GENEA log2FC", fc5[["GENEA"]], "2.275", 1e-10, "lt")
check(paste0(E, ":78"), "GENEC p (tied, exact)", p5[["GENEC"]], "0.7979797980", 1e-10, "lt")
check(paste0(E, ":79"), "GENEB p", p5[["GENEB"]], "0.1552447552", 1e-10, "lt")

report()
