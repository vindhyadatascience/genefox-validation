# R reference for Multi-omics GISTIC CNV layer (RNABrowser-dq78.3):
#   1. TCGA GISTIC2 discrete copy-number ({-1, 0, +1}) Kruskal-Wallis & median-only survival split.
#   2. cBioPortal GISTIC2 discrete CNA (>= 2 amplified, <= -2 deep deleted) combined with
#      protein-altering mutations over explicit assayed sample denominators.
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "multiomics_cnv_gistic", r_call = "kruskal.test() + survival::survdiff() + GISTIC alteration denominator")
suppressPackageStartupMessages(library(survival))

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

cnv <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1)
expr <- c(2.1, 2.5, 3.0, 4.2, 4.8, 5.1, 5.5, 7.2, 8.0, 8.6)
kw <- kruskal.test(expr, factor(cnv))
check(paste0(F, ":154"), "GISTIC tier Kruskal-Wallis H", unname(kw$statistic), "8.0181818181818159", tol = 1e-12)
check(paste0(F, ":155"), "GISTIC tier Kruskal-Wallis p", kw$p.value, "0.018149887636971514", tol = 1e-12)

times <- c(100, 140, 180, 220, 260, 310, 350, 420, 500, 620)
events <- c(1, 1, 1, 1, 0, 1, 0, 1, 0, 0)
med <- median(cnv)
arm <- ifelse(cnv > med, "High", "Low")
sd <- survdiff(Surv(times, events) ~ arm)
check(paste0(F, ":169"), "GISTIC median cut", med, "0.0", kind = "exact")
check(paste0(F, ":175"), "GISTIC median low count", sum(arm == "Low"), "7", kind = "exact")
check(paste0(F, ":175"), "GISTIC median high count", sum(arm == "High"), "3", kind = "exact")
check(paste0(F, ":177"), "GISTIC median log-rank chisq", sd$chisq, "3.603124942307339", tol = 1e-12)
check(paste0(F, ":178"), "GISTIC median log-rank p", pchisq(sd$chisq, 1, lower.tail = FALSE), "0.057671069229736228", tol = 1e-12)

# cBioPortal GISTIC >= 2 / <= -2 + protein-altering mutation over 6 assayed samples
profiled <- paste0("S", 1:6)
mut_samples <- c("S1", "S5")   # S2 Silent excluded
amp_samples <- c("S1", "S3")   # S6 value=1 (shallow gain) excluded
del_samples <- c("S4")
altered <- union(union(mut_samples, amp_samples), del_samples)
check(paste0(F, ":195"), "cBio profiled count", length(profiled), "6", kind = "exact")
check(paste0(F, ":196"), "cBio mutated count", length(mut_samples), "2", kind = "exact")
check(paste0(F, ":197"), "cBio amplified count", length(amp_samples), "2", kind = "exact")
check(paste0(F, ":198"), "cBio deep-deleted count", length(del_samples), "1", kind = "exact")
check(paste0(F, ":199"), "cBio altered count", length(altered), "4", kind = "exact")
check(paste0(F, ":200"), "cBio wildtype count", length(setdiff(profiled, altered)), "2", kind = "exact")
check(paste0(F, ":201"), "cBio alteration frequency", length(altered) / length(profiled), "0.66666666666666663", tol = 1e-12)

report()
