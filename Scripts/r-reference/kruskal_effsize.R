# Kruskal-Wallis effect size vs rstatix::kruskal_effsize (RNABrowser-327.9).
#
# rstatix 0.7.3 (eta_squared_h): effsize = (H - k + 1) / (n - k), method "eta2[H]", with H
# from kruskal_test (stats::kruskal.test, tie-corrected). GeneFox:
# Statistics.KruskalWallisResult.etaSquaredH. It can be negative (H < k - 1).
# rstatix and dunn.test 1.4.1 are pre-installed in the pinned genefox-r-tests:local image
# (SDK/containers/r-validation-env.json); versions are printed and land in .sessionInfo.txt.
# The Dunn z / p / BH literals stay pinned by dunn_posthoc.R (RAgreementDunnTests); this script
# adds the effect size and re-checks the Dunn table with dunn.test 1.4.1.
#
# Run (from the repo root via Scripts/r-reference/run.sh in genefox-r-tests:local,
# where rstatix and dunn.test 1.4.1 are already pinned by SDK/containers/install-r-tests.R):
#   Scripts/r-reference/run.sh kruskal_effsize
source("Scripts/r-reference/_common.R")
stopifnot(requireNamespace("rstatix", quietly = TRUE), requireNamespace("dunn.test", quietly = TRUE))
stopifnot(as.character(packageVersion("dunn.test")) == "1.4.1")
suppressMessages(library(rstatix))
suppressMessages(library(dunn.test))
show("rstatix version", as.character(packageVersion("rstatix")))
show("dunn.test version", as.character(packageVersion("dunn.test")))

K <- "FoxKit/Tests/FoxCoreTests/KruskalWallisDunnCompleteTests.swift"
eff <- function(groups) {
  d <- data.frame(value = unlist(groups, use.names = FALSE),
                  group = factor(rep(names(groups), lengths(groups)), levels = names(groups)))
  e <- kruskal_effsize(d, value ~ group)
  k <- kruskal.test(value ~ group, data = d)
  show(paste(names(groups), collapse = "/"), c(unname(k$statistic), e$effsize, e$n))
  stopifnot(as.character(e$method) == "eta2[H]")
  list(h = unname(k$statistic), eta = e$effsize, n = e$n, d = d)
}

section("dunn_posthoc.R fixture: k = 4, N = 21, tied blocks")
a <- eff(list(A = c(1.2, 3.4, 2.2, 5.0, 2.2), B = c(4.1, 6.3, 5.0, 7.7, 6.3, 5.5),
              C = c(8.0, 9.1, 7.7, 10.2), D = c(2.2, 3.0, 4.1, 1.0, 6.0, 3.4)))
check(paste0(K, ":27"), "H", a$h, "14.556172436316121", 1e-12)
check(paste0(K, ":28"), "eta2[H]", a$eta, "0.67977484919506592", 1e-12)
check(paste0(K, ":29"), "N (== 21)", a$n, "21", kind = "exact")
invisible(capture.output(dt <- dunn.test(a$d$value, a$d$group, method = "bh", altp = TRUE,
                                         kw = FALSE, table = FALSE, list = FALSE)))
show("dunn.test |Z|", sort(abs(dt$Z)))

section("Three separated groups")
b <- eff(list(Basal = c(1, 2, 3, 4, 5, 6), LumA = c(5, 6, 7, 8, 9, 10), LumB = c(9, 10, 11, 12, 13, 14)))
check(paste0(K, ":37"), "eta2[H]", b$eta, "0.77176741508347724", 1e-12)

section("H = 0: a negative eta2[H]")
# Note: rstatix 0.7.3 returned unclamped (H - k + 1)/(n - k) = -2/7; rstatix >= 1.1.0
# clamps negative eta2[H] to 0. GeneFox documents and emits the unclamped formula
# (H - k + 1)/(n - k) (ReportFigureMetadata.exploratoryKruskalWallisMethod).
z0 <- eff(list(X = c(3, 1, 2), Y = c(2, 3, 1), Z = c(1, 2, 3, 2)))
z0_unclamped <- (z0$h - 3 + 1) / (z0$n - 3)
show("X/Y/Z unclamped (H - k + 1)/(n - k)", z0_unclamped)
check(paste0(K, ":39"), "H", z0$h, "0.0", 1e-12)
check(paste0(K, ":40"), "eta2[H] unclamped (H - k + 1)/(n - k)", z0_unclamped, "-0.2857142857142857", 1e-12)
if (packageVersion("rstatix") >= "1.1.0") {
  check(paste0(K, ":40"), "eta2[H] rstatix >= 1.1.0 clamped", z0$eta, "0.0", 1e-12)
} else {
  check(paste0(K, ":40"), "eta2[H] rstatix 0.7.3", z0$eta, "-0.2857142857142857", 1e-12)
}

report()
