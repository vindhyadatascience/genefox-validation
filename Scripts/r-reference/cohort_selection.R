# R reference for cohort selections (RNABrowser-09h6):
#   CohortSelectionAnalysis.grouped / .differentialDesign  (FoxKit/Sources/FoxCore/Analyses/Cohorts/)
#   DifferentialExpressionRunner.runSelection               (the shared testPanel over a selection)
# Pinned by FoxKit/Tests/FoxCoreTests/CohortSelectionTests.swift and CohortSelectionRunnerTests.swift.
#
# Inputs: the CPTAC-3 fixture subset (CohortContextFixture.swift), patient tumors of the
# Kidney and Pancreas primary sites, one observation per case and sample type (repeat
# aliquots averaged in roster order), with the synthetic per-sample values the tests assign by
# roster position i:  gene A = ((i * 7919 + 13) %% 1009) / 100,  gene B = ((i * 104729 + 7) %% 997) / 100.
# The arrays below are those observations, in roster order, from an independent reading of the
# recorded JSON (tooling/09h6-evidence-20261017/reference_arrays.py), copied verbatim.
#
# R calls: wilcox.test(kidney, pancreas) (two-sided, R's default exact rule: no ties, n < 50),
# p.adjust(c(pA, pB), method = "BH"), median (type 7 = the middle value for odd n),
# mean(kidney) - mean(pancreas) (DE's log2-scale effect on log2(TPM+1) input).
source("Scripts/r-reference/_common.R")

kidney_a <- c(7.16, 5.63, 2.57, 9.6, 0.42, 5.2625, 4.06, 4.97, 2.2, 0.67, 6.573333333333333, 7.66, 5.8, 6.71, 5.47, 1.17, 6.16, 8.78, 2.66, 2.725, 7.645, 7.79, 7.17, 6.343333333333334, 3.063333333333333)
pancreas_a <- c(3.48, 2.86, 7.41, 6.03, 6.17, 3.42, 8.28, 0.92, 5.845000000000001, 4.27, 6.445, 1.07, 10.02, 5.43, 5.68, 3.9599999999999995, 5.64, 8.08, 3.49)
kidney_b <- c(0.95, 1.39, 2.27, 3.15, 5.79, 1.7, 6.38, 9.02, 5.65, 6.09, 6.103333333333334, 1.55, 0.82, 3.46, 9.62, 6.69, 8.156666666666666, 9.04, 0.83, 7.805, 2.67, 5.53, 8.61, 2.7466666666666666, 6.170000000000001)
pancreas_b <- c(4.91, 7.99, 1.25, 3.395, 7.41, 4.306666666666667, 8.44, 6.39, 5.085, 1.26, 4.28, 8.095, 2.88, 4.2, 4.5, 3.6799999999999997, 9.05, 1.28, 2.6)

section("gene A, Kidney vs Pancreas")
wa <- wilcox.test(kidney_a, pancreas_a)
show("ties", any(duplicated(c(kidney_a, pancreas_a))))
show("n", c(length(kidney_a), length(pancreas_a)))
check("FoxKit/Tests/FoxCoreTests/CohortSelectionTests.swift:383", "W (gene A)", unname(wa$statistic), "236.0", kind = "exact")
check("FoxKit/Tests/FoxCoreTests/CohortSelectionTests.swift:385", "p (gene A)", wa$p.value, "0.98129691283945986", 1e-12)
check("FoxKit/Tests/FoxCoreTests/CohortSelectionTests.swift:393", "median kidney (gene A)", median(kidney_a), "5.63", kind = "exact")
check("FoxKit/Tests/FoxCoreTests/CohortSelectionRunnerTests.swift:305", "DE p (gene A)", wa$p.value, "0.98129691283945986", 1e-12)

section("gene B, Kidney vs Pancreas")
wb <- wilcox.test(kidney_b, pancreas_b)
show("ties", any(duplicated(c(kidney_b, pancreas_b))))
show("W (gene B)", unname(wb$statistic))
check("FoxKit/Tests/FoxCoreTests/CohortSelectionRunnerTests.swift:306", "DE p (gene B)", wb$p.value, "0.94393096063209758", 1e-12)
q <- p.adjust(c(wa$p.value, wb$p.value), method = "BH")
show("BH q", q)
check("FoxKit/Tests/FoxCoreTests/CohortSelectionRunnerTests.swift:307", "DE q (gene B)", q[2], "0.98129691283945986", 1e-12)
check("FoxKit/Tests/FoxCoreTests/CohortSelectionRunnerTests.swift:308", "DE effect (gene B)", mean(kidney_b) - mean(pancreas_b), "0.098105263157894917", 1e-12)

report()
