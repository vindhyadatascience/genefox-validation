# R reference for cBioPortal TMB/mutation burden, MutSig (SMG), and treatment counts (RNABrowser-dq78.3).
#
# NOTE: CBioMutSigAnalysis, CBioMutationBurdenAnalysis, and CBioTreatmentAnalysis are explicitly
# provider-authored pass-through / strict-admission surfaces: GeneFox never recomputes MutSig p/q,
# TMB megabase denominators, or cross-row treatment percentages. This script pins the descriptive
# quantile summary (type = 7) and strict count/rank retention invariants.
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "cbio_smg_tmb_treatment", r_call = "quantile(tmb, c(0.25, 0.5, 0.75), type = 7) + mean(tmb) + pass-through count invariants")

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

tmb <- c(0.4, 1.2, 2.8, 5.6, 12.4, 24.0)
q <- unname(quantile(tmb, c(0.25, 0.5, 0.75), type = 7))
check(paste0(F, ":324"), "TMB Q1 (type 7)", q[1], "1.5999999999999999", tol = 1e-12)
check(paste0(F, ":325"), "TMB median (type 7)", q[2], "4.1999999999999993", tol = 1e-12)
check(paste0(F, ":326"), "TMB Q3 (type 7)", q[3], "10.700000000000001", tol = 1e-12)
check(paste0(F, ":327"), "TMB mean", mean(tmb), "7.7333333333333334", tol = 1e-12)

mutsig_counts <- c(TP53 = 310L, PIK3CA = 280L)
check(paste0(F, ":338"), "MutSig rank-1 TP53 mutations retained", unname(mutsig_counts["TP53"]), "310", kind = "exact")
check(paste0(F, ":339"), "MutSig rank-2 PIK3CA mutations retained", unname(mutsig_counts["PIK3CA"]), "280", kind = "exact")

report()
