# RNABrowser-327.23 / F4 and F19: explicit input scrub, R KM curve, and violin medians.
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))
K <- "FoxKit/Tests/FoxCoreTests/KaplanMeierNaNTimeTests.swift:nanAndNegativeTimesAreExcludedNotPlotted"
V <- "FoxKit/Tests/FoxCoreTests/FoxViolinMedianTests.swift"
section("F4: non-finite/negative times cannot enter a curve")
arm <- data.frame(t=c(10, NaN, Inf, -5, 20), status=c(1,1,0,1,0))
valid <- arm[is.finite(arm$t) & arm$t >= 0, ]
fit <- survfit(Surv(t, status) ~ 1, data=valid)
check(K, "finite nonnegative patients", nrow(valid), "2", kind="exact")
check(K, "survival at event day10", fit$surv[fit$time == 10], "0.5", kind="exact")
check(K, "event time in years", fit$time[fit$time == 10] / 365.25, "0.027378507871321012", 1e-12)
section("F19: R medians for the actual violin fixtures")
check(paste0(V, ":violinMedianMatchesROnOddN"), "odd-n median", median(c(1,2,9)), "2.0", kind="exact")
check(paste0(V, ":violinMedianMatchesROnEvenN"), "even-n median", median(c(1,2,3,10)), "2.5", kind="exact")
stopifnot(report() == 0)
