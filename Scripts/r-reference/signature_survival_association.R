# R reference for SignatureSurvivalAssociation (RNABrowser-dq78.3):
#   Multi-gene z-score mean signature -> median split (ties to Lower) ->
#   survival::survdiff (log-rank) + survival::coxph(ties = 'breslow').
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "signature_survival_association", r_call = "rowMeans(scale(G)) + median split + survdiff() + coxph(ties = 'breslow')")
suppressPackageStartupMessages(library(survival))

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

G1 <- c(1.0, 2.0, 2.5, 3.0, 4.0, 4.5, 5.5, 6.0, 7.0, 7.5, 8.5, 9.5)
G2 <- c(2.0, 1.5, 3.0, 3.5, 4.2, 5.0, 5.2, 6.5, 7.2, 8.0, 8.8, 9.2)
G3 <- c(1.5, 2.2, 2.8, 3.1, 3.8, 4.8, 5.8, 6.1, 6.9, 7.8, 8.1, 9.8)
sig_score <- rowMeans(cbind(as.numeric(scale(G1)), as.numeric(scale(G2)), as.numeric(scale(G3))))

times <- c(650, 290, 540, 480, 190, 390, 310, 430, 210, 170, 130, 80)
events <- c(0, 1, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1)

med <- median(sig_score)
arm <- factor(ifelse(sig_score > med, "High", "Low"), levels = c("Low", "High"))
sd <- survdiff(Surv(times, events) ~ arm)
cx <- coxph(Surv(times, events) ~ arm, ties = "breslow")

check(paste0(F, ":260"), "z-mean signature median cut", med, "-0.031583228787948905", tol = 1e-12)
check(paste0(F, ":266"), "signature median log-rank chisq", sd$chisq, "5.2053827269113144", tol = 1e-12)
check(paste0(F, ":267"), "signature median log-rank p", pchisq(sd$chisq, 1, lower.tail = FALSE), "0.022517057125500992", tol = 1e-12)
check(paste0(F, ":269"), "signature Breslow Cox beta", unname(coef(cx)), "1.6901048242963352", tol = 1e-7)
check(paste0(F, ":270"), "signature Breslow Cox SE", sqrt(vcov(cx)[1, 1]), "0.82515148058786603", tol = 1e-7)
check(paste0(F, ":271"), "signature Breslow Cox HR", exp(unname(coef(cx))), "5.4200488281586523", tol = 1e-6)

report()
