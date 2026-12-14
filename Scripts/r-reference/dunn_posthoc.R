# R reference for FoxCore Dunn post-hoc (FoxKit/Sources/FoxCore/Statistics/DunnPostHoc.swift,
# Statistics.dunnForValueArrays) and the Kruskal-Wallis omnibus it carries.
# Pinned by FoxKit/Tests/FoxCoreTests/RAgreementDunnTests.swift.  (RNABrowser-3an)
#
# Run (from the repo root in the pinned genefox-r-tests:local image where dunn.test 1.4.1 and
# FSA are pre-installed from the dated Posit snapshot in SDK/containers/install-r-tests.R):
#   docker run --rm -v "$PWD":/work:ro -w /work genefox-r-tests:local \
#     Rscript --vanilla Scripts/r-reference/dunn_posthoc.R > Scripts/r-reference/dunn_posthoc.out.txt
#
# FoxCore's Dunn: one pooled, tie-averaged ranking; z = (meanRank_i - meanRank_j) / SE with
# SE = sqrt((N(N+1)/12 - sum(t^3 - t) / (12(N-1))) * (1/n_i + 1/n_j)) (tie-corrected);
# p two-sided normal; Benjamini-Hochberg across all k(k-1)/2 pairs; pairs i < j in the
# caller's group order, z signed first minus second.
# Matching references:
#   dunn.test::dunn.test(x, g, method = "bh", altp = TRUE)   (altp = TRUE: two-sided p;
#     the package default altp = FALSE reports p = P(Z > |z|), half of FoxCore's)
#   FSA::dunnTest(x ~ g, method = "bh")                      (two-sided, built on dunn.test)
#   stats::kruskal.test for the omnibus (tie-corrected H, chi-squared k - 1 df).

source("Scripts/r-reference/_common.R")
set_meta(method = "dunn_posthoc", r_call = "kruskal.test(x, g) + dunn.test::dunn.test(x, g, method='bh', altp=TRUE) + FSA::dunnTest + p.adjust(..., 'BH')")
stopifnot(requireNamespace("dunn.test", quietly = TRUE), requireNamespace("FSA", quietly = TRUE))
stopifnot(as.character(packageVersion("dunn.test")) == "1.4.1")
library(dunn.test)
suppressMessages(library(FSA))
f <- function(x) paste(format(x, digits = 17), collapse = ", ")

# Four groups, unequal sizes, six tied blocks (2.2 x3; 3.4, 4.1, 5.0, 6.3, 7.7 x2).
groups <- list(
  A = c(1.2, 3.4, 2.2, 5.0, 2.2),
  B = c(4.1, 6.3, 5.0, 7.7, 6.3, 5.5),
  C = c(8.0, 9.1, 7.7, 10.2),
  D = c(2.2, 3.0, 4.1, 1.0, 6.0, 3.4)
)
x <- unlist(groups, use.names = FALSE)
g <- factor(rep(names(groups), lengths(groups)), levels = names(groups))

kw <- kruskal.test(x, g)
cat("## kruskal.test\n")
cat("H = ", f(unname(kw$statistic)), "\n", sep = "")
cat("df = ", unname(kw$parameter), "\n", sep = "")
cat("p = ", f(kw$p.value), "\n\n", sep = "")

cat("## dunn.test::dunn.test(x, g, method = \"bh\", altp = TRUE)\n")
# dunn.test prints its own table regardless; captured so this file holds only 17-digit values.
invisible(capture.output(dt <- dunn.test(x, g, method = "bh", altp = TRUE, kw = FALSE,
                                         table = FALSE, list = FALSE)))
for (i in seq_along(dt$comparisons)) {
  cat(dt$comparisons[i], ": Z = ", f(dt$Z[i]), ", altP = ", f(dt$altP[i]),
      ", altP.adjusted = ", f(dt$altP.adjusted[i]), "\n", sep = "")
}
cat("\n")

cat("## FSA::dunnTest(x ~ g, method = \"bh\")\n")
ft <- dunnTest(x ~ g, method = "bh")$res
for (i in seq_len(nrow(ft))) {
  cat(as.character(ft$Comparison[i]), ": Z = ", f(ft$Z[i]), ", P.unadj = ", f(ft$P.unadj[i]),
      ", P.adj = ", f(ft$P.adj[i]), "\n", sep = "")
}
cat("\n")

# Independent recomputation in FoxCore's pair order (i < j, z = first - second), as a
# cross-check that the package labels are read the right way round.
r <- rank(x); N <- length(x); tt <- table(x)
v <- N * (N + 1) / 12 - sum(tt^3 - tt) / (12 * (N - 1))
mr <- tapply(r, g, mean); n <- tapply(r, g, length)
pr <- combn(4, 2)
z <- apply(pr, 2, function(p) (mr[p[1]] - mr[p[2]]) / sqrt(v * (1 / n[p[1]] + 1 / n[p[2]])))
pz <- 2 * pnorm(-abs(z))
cat("## by definition, FoxCore pair order\n")
for (k in seq_len(ncol(pr))) {
  cat(names(groups)[pr[1, k]], " vs ", names(groups)[pr[2, k]],
      ": meanRankDiff = ", f(unname(mr[pr[1, k]] - mr[pr[2, k]])),
      ", z = ", f(unname(z[k])), ", p = ", f(pz[k]),
      ", BH = ", f(p.adjust(pz, "BH")[k]), "\n", sep = "")
}

# dunn.test's / FSA's BH column is p * m / rank WITHOUT the step-up running minimum, so it
# is not monotone in p and differs from p.adjust(, "BH") wherever the minimum binds (here
# A - C: 0.00643 vs 0.00583). FoxCore's benjaminiHochberg applies the running minimum.
cat("\n## BH convention check\n")
cat("dunn.test altP.adjusted equals p.adjust(altP, \"BH\") = ",
    isTRUE(all.equal(dt$altP.adjusted, p.adjust(dt$altP, "BH"))), "\n", sep = "")
cat("p.adjust(altP, \"BH\") in dunn.test order = ", f(p.adjust(dt$altP, "BH")), "\n", sep = "")
cat("\n## package versions\n")
cat("dunn.test ", as.character(packageVersion("dunn.test")), "\n", sep = "")
cat("FSA ", as.character(packageVersion("FSA")), "\n", sep = "")

D <- "FoxKit/Tests/FoxCoreTests/RAgreementDunnTests.swift"
check(paste0(D, ":82"), "kruskal H", unname(kw$statistic), "14.556172436316121", tol = 1e-12)
check(paste0(D, ":85"), "kruskal df", unname(kw$parameter), "3", kind = "exact")
check(paste0(D, ":83"), "kruskal p", kw$p.value, "0.002238033839513591", tol = 1e-12, kind = "rel")
bh_std <- p.adjust(pz, "BH")
pinned <- list(
  list(k = 1, line = 95, mr = "-7.9500000000000002", z = "-2.1221389364175232", p = "0.033826072544791426", bh = "0.067652145089582852"),
  list(k = 2, line = 98, mr = "-13.574999999999999", z = "-3.2709656370195987", p = "0.0010718093313916983", bh = "0.0058292288876981178"),
  list(k = 3, line = 100, mr = "-1.2000000000000002", z = "-0.32032285832717333", p = "0.74872359687687573", bh = "0.74872359687687573"),
  list(k = 4, line = 102, mr = "-5.625", z = "-1.40854442149637", p = "0.15896992297453488", bh = "0.19076390756944187"),
  list(k = 5, line = 104, mr = "6.75", z = "1.8897606454763995", p = "0.058789979118439244", bh = "0.088184968677658862"),
  list(k = 6, line = 106, mr = "12.375", z = "3.0987977272920144", p = "0.0019430762958993727", bh = "0.0058292288876981178")
)
for (row in pinned) {
  k <- row$k
  pair_lbl <- paste0(names(groups)[pr[1, k]], "-", names(groups)[pr[2, k]])
  w <- paste0(D, ":", row$line)
  check(w, paste(pair_lbl, "meanRankDiff"), unname(mr[pr[1, k]] - mr[pr[2, k]]), row$mr, tol = 1e-12)
  check(w, paste(pair_lbl, "z"), unname(z[k]), row$z, tol = 1e-12)
  check(w, paste(pair_lbl, "p"), pz[k], row$p, tol = 2e-7, kind = "rel")
  check(w, paste(pair_lbl, "BH"), bh_std[k], row$bh, tol = 2e-7, kind = "rel")
}

report()
