# R reference for the matched model-versus-tumor estimand (RNABrowser-5mzi):
#   CohortMatchedContrast.contrast / .panel      (FoxKit/Sources/FoxCore/Analyses/Cohorts/)
# Pinned by FoxKit/Tests/FoxCoreTests/CohortMatchedContrastTests.swift.
#
# Estimand: per donor, d = mean(the donor's eligible models) - mean(the donor's primary-tumor
# aliquots), one d per donor. R calls: wilcox.test(d, conf.int = TRUE) with R 4.6.1's defaults
# (exact = NULL, correct = TRUE: exact conditional distribution below 50 values, ties
# included; otherwise the tie- and continuity-corrected normal approximation), and
# p.adjust(p, method = "BH") over the genes of a panel.
#
# Inputs:
#  1. A hand-built eight-donor fixture (the test's own sample values): donors with one to three
#     models, one with two tumor aliquots, and |0.5| tied between two donors.
#  2. The recorded HCMI-CMDC fixture (CohortContextFixture.swift), primary site Colon, model
#     specimen type 3D Organoid, with the synthetic per-sample values the tests assign by roster
#     position i: gene A v(i) = ((i * 7919 + 13) %% 1009) / 100, gene B w(i) = ((i * 104729 + 7) %% 997) / 100.
#     The d arrays are an independent reading of the recorded JSON
#     (tooling/5mzi-evidence-20261018/matched_arrays.py), copied verbatim (repr round-trips).
#  3. The same over every primary site (78 donors: the asymptotic path).
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/matched_donor_contrast.R
source("Scripts/r-reference/_common.R")
T <- "FoxKit/Tests/FoxCoreTests/CohortMatchedContrastTests.swift"

section("Hand-built eight donors")
d_hand <- c(mean(c(6, 7)) - 5, 3.5 - 3, 6.2 - mean(c(4, 4.4)), mean(c(1, 2, 1.5)) - 2,
            9.5 - 7, 1.25 - 1, mean(c(6.75, 7.25)) - 6, 6.3 - 3.3)
show("d", d_hand)
h <- suppressWarnings(wilcox.test(d_hand, conf.int = TRUE))
show("method", h$method)
check(paste0(T, ":hand"), "V", unname(h$statistic), "33.5", kind = "exact")
check(paste0(T, ":hand"), "p", h$p.value, "0.03125", 1e-12)
check(paste0(T, ":hand"), "HL estimate", unname(h$estimate), "1.25", 1e-9)
check(paste0(T, ":hand"), "CI low", h$conf.int[1], "0.25", 1e-9)
check(paste0(T, ":hand"), "CI high", h$conf.int[2], "2.5", 1e-9)
# The negative control's arithmetic: eleven models treated as independent pairs.
d_models <- c(6 - 5, 7 - 5, 3.5 - 3, 6.2 - 4.2, 1 - 2, 2 - 2, 1.5 - 2, 9.5 - 7, 1.25 - 1, 6.75 - 6, 7.25 - 6, 6.3 - 3.3)
show("models-as-pairs p (must differ)", suppressWarnings(wilcox.test(d_models))$p.value)

section("HCMI-CMDC, Colon, 3D Organoid: gene A")
d <- c(-1.3850000000000007, -1.2400000000000002, 0.8399999999999999, -1.5149999999999997, -0.9500000000000002, -1.5299999999999994, 1.5299999999999998, -4.59, -4.37, -2.079999999999999, 2.0700000000000003, -1.5299999999999994, -7.03, -1.5300000000000002, -7.03, -4.050000000000001, 3.6399999999999997, -2.48, 3.0599999999999996)
show("n donors", length(d))
a <- suppressWarnings(wilcox.test(d, conf.int = TRUE))
show("method", a$method)
check(paste0(T, ":hcmiA"), "V", unname(a$statistic), "46.0", kind = "exact")
check(paste0(T, ":hcmiA"), "p", a$p.value, "0.048069000244140625", 1e-12)
check(paste0(T, ":hcmiA"), "HL estimate", unname(a$estimate), "-1.5299999999999994", 1e-9)
check(paste0(T, ":hcmiA"), "CI low", a$conf.int[1], "-2.9499999999999997", 1e-9)
check(paste0(T, ":hcmiA"), "CI high", a$conf.int[2], "-2.2204460492503131e-16", 1e-9)

section("HCMI-CMDC, Colon, 3D Organoid: gene B, and BH over the two")
dw <- c(-1.6849999999999996, 6.16, -0.54, -0.6800000000000015, 1.91, 0.43999999999999995, -0.43999999999999995, -8.65, 3.8600000000000003, -3.2699999999999996, -4.390000000000001, 0.4399999999999995, -0.8800000000000003, 0.43999999999999995, -0.8800000000000003, 7.340000000000001, -4.3950000000000005, -7.62, -0.8799999999999999)
b <- suppressWarnings(wilcox.test(dw, conf.int = TRUE))
check(paste0(T, ":hcmiB"), "p", b$p.value, "0.22129440307617188", 1e-12)
q <- p.adjust(c(a$p.value, b$p.value), method = "BH")
check(paste0(T, ":panel"), "q gene A", q[1], "0.09613800048828125", 1e-12)
check(paste0(T, ":panel"), "q gene B", q[2], "0.22129440307617188", 1e-12)

section("HCMI-CMDC, every site, 3D Organoid (78 donors, asymptotic)")
da <- c(7.32, -1.709999999999999, 2.3600000000000003, -2.36, -1.3850000000000007, 8.56, -5.83, -1.2400000000000002, 0.8399999999999999, 8.89, 5.54, -1.1799999999999997, -5.53, 1.13, -1.5149999999999997, -0.9500000000000002, 0.6499999999999995, -3.335, -6.7700000000000005, 4.2700000000000005, -3.049999999999999, -0.2999999999999998, 1.53, 1.6600000000000001, 5.91, -1.5299999999999994, -1.5299999999999994, 1.6600000000000001, 1.5299999999999998, 5.34, -0.78, -4.59, 5.709999999999999, 1.53, -1.6900000000000004, -0.1599999999999997, -4.37, -4.039999999999999, -2.079999999999999, -3.33, 1.9000000000000004, -1.53, 2.0700000000000003, -1.5299999999999994, 2.0700000000000003, 6.49, -4.6000000000000005, -7.03, -4.59, -1.5300000000000002, 1.5299999999999994, -1.5300000000000002, -0.4350000000000005, 0.8300000000000001, 0.8599999999999999, -7.03, 6.82, 3.5999999999999996, -0.3699999999999999, 0.9500000000000002, 5.79, -1.2000000000000002, 4.669999999999999, 1.1549999999999994, -4.050000000000001, 4.484999999999999, 3.6399999999999997, -2.48, -0.5800000000000001, 1.1433333333333335, 5.54, -0.4750000000000001, 8.56, -2.7699999999999996, 3.0599999999999996, 4.34, 3.6599999999999993, -0.29000000000000004)
x <- suppressWarnings(wilcox.test(da, conf.int = TRUE))
show("method", x$method)
check(paste0(T, ":asymptotic"), "V", unname(x$statistic), "1699.0", kind = "exact")
check(paste0(T, ":asymptotic"), "p", x$p.value, "0.43129022855719401", 1e-12)
check(paste0(T, ":asymptotic"), "HL estimate", unname(x$estimate), "0.29007570821263629", 1e-6)

report()
