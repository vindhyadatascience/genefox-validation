# Survival-figure time scrub (FoxSurvivalFigure.scrub): Kaplan-Meier survival and the number
# at risk at an arbitrary time x, vs survival's summary.survfit.
#
# R call: summary(survfit(Surv(t, s) ~ 1, data = arm), times = x, extend = TRUE)
#   $surv   -- the right-continuous KM step at x (the drop at an event time is included)
#   $n.risk -- #{T >= x}: patients who died or were censored AT x are still at risk at x.
#   extend = TRUE lets times beyond the last observation return a row (n.risk 0).
#   Times are in years (days / 365.25), as in the test; each x is queried separately.
# Before an arm's first time the scrub reads S = 1, as R does (RNABrowser-uz0p.1; compared
#   below at x = -0.1 yr).
# Past an arm's last EVENT the scrub carries S forward through its last follow-up, as R does,
#   and is nil beyond it, where summary(..., extend = FALSE) returns no row (uz0p.1; compared
#   below at 350 d and 2.0 yr).
# Not compared (an app convention the test documents, not an R claim): an arm whose patients
#   were not supplied has an unknown (nil) at-risk count, or 0 when supplied empty.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/km_scrub.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))
K <- "FoxKit/Tests/FoxCoreTests/FoxSurvivalScrubTests.swift"

# Copied verbatim from the test's doc comment / eventsA / eventsB.
a <- data.frame(t = c(100, 200, 200, 300, 400, 500) / 365.25, s = c(1, 0, 1, 1, 0, 0))
b <- data.frame(t = c(150, 150, 250, 350) / 365.25, s = c(1, 1, 0, 1))
fa <- survfit(Surv(t, s) ~ 1, data = a)
fb <- survfit(Surv(t, s) ~ 1, data = b)
at <- function(fit, years) {
  s <- summary(fit, times = years, extend = TRUE)
  list(surv = s$surv, n.risk = s$n.risk)
}

section("rAgreement: x = 0, 100, 150, 200, 250, 182.625, 300 days")
days <- c(0, 100, 150, 200, 250, 182.625, 300)
survA <- c("1.0", "0.833333333333333", "0.833333333333333", "0.666666666666667",
           "0.666666666666667", "0.833333333333333", "0.444444444444444")
riskA <- c(6, 6, 5, 5, 3, 5, 3)
survB <- c("1.0", "1.0", "0.5", "0.5", "0.5", "0.5", "0.5")
riskB <- c(4, 4, 4, 2, 2, 2, 1)
for (i in seq_along(days)) {
  ra <- at(fa, days[i] / 365.25); rb <- at(fb, days[i] / 365.25)
  cat(sprintf("  x = %7.3f d   A: S = %s, n.risk = %d   B: S = %s, n.risk = %d\n", days[i],
              format(ra$surv, digits = 17), ra$n.risk, format(rb$surv, digits = 17), rb$n.risk))
  lineA <- if (i <= 4) 67 else 68
  check(paste0(K, ":", lineA), sprintf("A surv @ %g d", days[i]), ra$surv, survA[i], 1e-12, "lt")
  check(paste0(K, ":69"), sprintf("A n.risk @ %g d", days[i]), ra$n.risk, as.character(riskA[i]), kind = "exact")
  check(paste0(K, ":70"), sprintf("B surv @ %g d", days[i]), rb$surv, survB[i], 1e-12, "lt")
  check(paste0(K, ":71"), sprintf("B n.risk @ %g d", days[i]), rb$n.risk, as.character(riskB[i]), kind = "exact")
}

section("rightContinuousAtAnEvent: A at 200 d, and 1e-6 yr either side")
for (case in list(list(0, 90, "0.666666666666667", 5), list(-1e-6, 95, "0.833333333333333", 5),
                  list(1e-6, 100, "0.666666666666667", 3))) {
  r <- at(fa, 200 / 365.25 + case[[1]])
  show(sprintf("A @ 200 d %+g yr: S, n.risk", case[[1]]), c(r$surv, r$n.risk))
  check(paste0(K, ":", case[[2]]), sprintf("A surv @ 200 d %+g yr", case[[1]]), r$surv, case[[3]], 1e-12, "lt")
  check(paste0(K, ":", case[[2]]), sprintf("A n.risk @ 200 d %+g yr", case[[1]]), r$n.risk, as.character(case[[4]]), kind = "exact")
}

section("outsideTheCurve: S = 1 before the first time, at-risk counts (and B's 0 at its final event)")
e1 <- at(fa, -0.1); e2 <- at(fb, -0.1)
show("x = -0.1 yr: A n.risk, B n.risk", c(e1$n.risk, e2$n.risk))
check(paste0(K, ":107"), "A surv @ -0.1 yr", e1$surv, "1.0", 1e-12, "lt")
check(paste0(K, ":108"), "B surv @ -0.1 yr", e2$surv, "1.0", 1e-12, "lt")
check(paste0(K, ":107"), "A n.risk @ -0.1 yr", e1$n.risk, "6", kind = "exact")
check(paste0(K, ":108"), "B n.risk @ -0.1 yr", e2$n.risk, "4", kind = "exact")
la <- at(fa, 350 / 365.25); lb <- at(fb, 350 / 365.25)
show("x = 350 d: A S (carried forward), n.risk", c(la$surv, la$n.risk))
check(paste0(K, ":115"), "A surv @ 350 d (carried)", la$surv, "0.444444444444444", 1e-12, "lt")
show("x = 350 d: B S, n.risk", c(lb$surv, lb$n.risk))
check(paste0(K, ":115"), "A n.risk @ 350 d", la$n.risk, "2", kind = "exact")
check(paste0(K, ":116"), "B surv @ 350 d", lb$surv, "0.0", 1e-12, "lt")
check(paste0(K, ":116"), "B n.risk @ 350 d", lb$n.risk, "1", kind = "exact")
ba <- at(fa, 2.0); bb <- at(fb, 2.0)
show("x = 2.0 yr: A n.risk, B n.risk", c(ba$n.risk, bb$n.risk))
check(paste0(K, ":122"), "A n.risk @ 2.0 yr", ba$n.risk, "0", kind = "exact")
check(paste0(K, ":123"), "B n.risk @ 2.0 yr", bb$n.risk, "0", kind = "exact")
# extend = FALSE (the default): no row past the last follow-up, the scrub's nil.
check(paste0(K, ":122"), "A rows @ 2.0 yr, extend = FALSE", length(summary(fa, times = 2.0)$surv), "0", kind = "exact")
check(paste0(K, ":123"), "B rows @ 2.0 yr, extend = FALSE", length(summary(fb, times = 2.0)$surv), "0", kind = "exact")

section("unknownRiskSet: A at 150 d")
u <- at(fa, 150 / 365.25)
check(paste0(K, ":135"), "A surv @ 150 d", u$surv, "0.833333333333333", 1e-12, "lt")
check(paste0(K, ":135"), "A n.risk @ 150 d", u$n.risk, "5", kind = "exact")

report()
