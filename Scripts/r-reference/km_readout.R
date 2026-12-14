# Survival hover/drag readout (FoxSurvivalScrubIndex, RNABrowser-uz0p.1): Kaplan-Meier survival
# and the number at risk at a time, vs survival's summary.survfit, including a time before the
# first event (where R's S is 1, and the readout now says so instead of nothing) and two ties.
#
# R call: summary(survfit(Surv(t, s) ~ 1, data = arm), times = x)  -- one x at a time.
#   $surv   -- right-continuous KM step (the drop at an event time is included); 1 before any event
#   $n.risk -- #{T >= x}: left-continuous, a patient who dies or is censored AT x is still at risk.
# Times are in years (days / 365.25), as in the test.
# The card text (percent of these surv values, "0.3 yr") is printed for the reader, and its
# percents are compared as round(100 * S) on the values R produced.
#
# Run (from the repo root):  Scripts/r-reference/run.sh km_readout
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))
K <- "FoxKit/Tests/FoxCoreTests/FoxSurvivalReadoutTests.swift"

# Copied verbatim from the test's doc comment / low / high.
low  <- data.frame(t = c(60, 120, 120, 120, 240, 300, 400) / 365.25, s = c(1, 1, 1, 0, 0, 1, 0))
high <- data.frame(t = c(30, 90, 180, 180, 270) / 365.25,           s = c(0, 1, 1, 0, 1))
fl <- survfit(Surv(t, s) ~ 1, data = low)
fh <- survfit(Surv(t, s) ~ 1, data = high)
at <- function(fit, years) {
  s <- summary(fit, times = years)
  list(surv = s$surv, n.risk = s$n.risk)
}

section("rAgreement: x = -30, 0, 45 (before any event), 60, 119, 120 (Low tie), 150, 180 (High tie), 250, 270 days")
days <- c(-30, 0, 45, 60, 119, 120, 150, 180, 250, 270)
survLow <- c("1.0", "1.0", "1.0", "0.857142857142857", "0.857142857142857", "0.571428571428571",
             "0.571428571428571", "0.571428571428571", "0.571428571428571", "0.571428571428571")
riskLow <- c(7, 7, 7, 7, 6, 6, 3, 3, 2, 2)
survHigh <- c("1.0", "1.0", "1.0", "1.0", "0.75", "0.75", "0.75", "0.5", "0.5", "0.0")
riskHigh <- c(5, 5, 4, 4, 3, 3, 3, 3, 1, 1)
for (i in seq_along(days)) {
  rl <- at(fl, days[i] / 365.25); rh <- at(fh, days[i] / 365.25)
  cat(sprintf("  x = %6.1f d   Low: S = %s, n.risk = %d   High: S = %s, n.risk = %d\n", days[i],
              format(rl$surv, digits = 17), rl$n.risk, format(rh$surv, digits = 17), rh$n.risk))
  lineL <- if (i <= 5) 49 else 50
  check(paste0(K, ":", lineL), sprintf("Low surv @ %g d", days[i]), rl$surv, survLow[i], 1e-12, "lt")
  check(paste0(K, ":51"), sprintf("Low n.risk @ %g d", days[i]), rl$n.risk, as.character(riskLow[i]), kind = "exact")
  check(paste0(K, ":52"), sprintf("High surv @ %g d", days[i]), rh$surv, survHigh[i], 1e-12, "lt")
  check(paste0(K, ":53"), sprintf("High n.risk @ %g d", days[i]), rh$n.risk, as.character(riskHigh[i]), kind = "exact")
}

section("cardText: whole percents of R's S at the snapped times (120 d, 0 d, 300 d)")
pct <- function(s) floor(100 * s + 0.5)
t120l <- at(fl, 120 / 365.25); t120h <- at(fh, 120 / 365.25)
show("120 d: High %, Low %", c(pct(t120h$surv), pct(t120l$surv)))
check(paste0(K, ":76"), "High % @ 120 d", pct(t120h$surv), "75", kind = "exact")
check(paste0(K, ":76"), "Low % @ 120 d", pct(t120l$surv), "57", kind = "exact")
t0l <- at(fl, 0); t0h <- at(fh, 0)
check(paste0(K, ":81"), "High % @ 0 d", pct(t0h$surv), "100", kind = "exact")
check(paste0(K, ":81"), "Low % @ 0 d", pct(t0l$surv), "100", kind = "exact")
t300l <- at(fl, 300 / 365.25); t300h <- summary(fh, times = 300 / 365.25, extend = TRUE)
show("300 d: Low S; High n.risk (extend = TRUE)", c(t300l$surv, t300h$n.risk))
check(paste0(K, ":86"), "High n.risk @ 300 d", t300h$n.risk, "0", kind = "exact")
check(paste0(K, ":87"), "Low % @ 300 d", pct(t300l$surv), "29", kind = "exact")
show("0.3285 yr card title (one decimal)", 120 / 365.25)

section("pastTheLastEvent: carried through the last follow-up, NA beyond (extend = FALSE)")
rows <- function(fit, d) length(summary(fit, times = d / 365.25)$surv)
c350 <- at(fl, 350 / 365.25); c400 <- at(fl, 400 / 365.25)
show("Low @ 350 d (between last event 300 and last censoring 400): S, n.risk", c(c350$surv, c350$n.risk))
check(paste0(K, ":103"), "Low surv @ 350 d (carried)", c350$surv, "0.285714285714286", 1e-12, "lt")
check(paste0(K, ":104"), "Low n.risk @ 350 d", c350$n.risk, "1", kind = "exact")
check(paste0(K, ":109"), "Low surv @ 400 d (last follow-up)", c400$surv, "0.285714285714286", 1e-12, "lt")
check(paste0(K, ":105"), "High rows @ 350 d (past its last follow-up, 270 d)", rows(fh, 350), "0", kind = "exact")
check(paste0(K, ":111"), "Low rows @ 450 d (past its last follow-up)", rows(fl, 450), "0", kind = "exact")

section("figureTail: plot.survfit draws each arm to max(fit$time), its last follow-up (FoxSurvivalTailTests)")
T <- "FoxKit/Tests/FoxCoreTests/FoxSurvivalTailTests.swift"
lowLast <- max(fl$time) * 365.25; highLast <- max(fh$time) * 365.25
show("Low, High: last follow-up (days); Low S there", c(lowLast, highLast, fl$surv[length(fl$surv)]))
check(paste0(T, ":52"), "Low last follow-up (d), a censoring", lowLast, "400.0", 1e-9, "lt")
check(paste0(T, ":52"), "Low status at its last time (0 = censored)", low$s[which.max(low$t)], "0", kind = "exact")
check(paste0(T, ":59"), "Low S at its last follow-up", fl$surv[length(fl$surv)], "0.285714285714286", 1e-9, "lt")
check(paste0(T, ":78"), "High last follow-up (d), a death", highLast, "270.0", 1e-9, "lt")

report()
