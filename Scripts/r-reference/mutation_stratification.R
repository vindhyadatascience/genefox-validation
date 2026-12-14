# R reference for MutationStratification (RNABrowser-dq78.3):
#   TCGA barcode-to-patient collapse -> Mutant vs WT stratification ->
#   wilcox.test (expression), survdiff (log-rank), and Breslow coxph (survival).
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "mutation_stratification", r_call = "wilcox.test() + survival::survdiff() + survival::coxph(ties = 'breslow')")
suppressPackageStartupMessages(library(survival))

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

barcodes <- sprintf("TCGA-AA-%04d-01A", 1:14)
patients <- sub("^([^-]+-[^-]+-[^-]+).*", "\\1", barcodes)
mut_ids <- sprintf("TCGA-AA-%04d", 1:6)
is_mut <- patients %in% mut_ids

expr <- c(8.5, 9.2, 7.8, 10.1, 8.9, 9.6, 4.1, 5.2, 4.8, 3.9, 5.5, 4.4, 5.0, 4.6)
times <- c(90, 120, 150, 200, 240, 310, 220, 280, 340, 410, 480, 520, 600, 700)
events <- c(1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0)

mw <- wilcox.test(expr[is_mut], expr[!is_mut])
check(paste0(F, ":228"), "Mutant vs WT wilcox W", unname(mw$statistic), "48.0", tol = 1e-12)
check(paste0(F, ":229"), "Mutant vs WT wilcox p", mw$p.value, "0.000666000666000666", tol = 1e-12)

arm <- factor(ifelse(is_mut, "Mutant", "WT"), levels = c("WT", "Mutant"))
sd <- survdiff(Surv(times, events) ~ arm)
cx <- coxph(Surv(times, events) ~ arm, ties = "breslow")
check(paste0(F, ":232"), "Mutant vs WT log-rank chisq", sd$chisq, "8.8501969731140893", tol = 1e-12)
check(paste0(F, ":233"), "Mutant vs WT log-rank p", pchisq(sd$chisq, 1, lower.tail = FALSE), "0.0029305726371918008", tol = 1e-12)
check(paste0(F, ":236"), "Mutant vs WT Breslow Cox beta", unname(coef(cx)), "2.6349810864131178", tol = 1e-7)
check(paste0(F, ":237"), "Mutant vs WT Breslow Cox SE", sqrt(vcov(cx)[1, 1]), "1.1179911454008815", tol = 1e-7)

report()
