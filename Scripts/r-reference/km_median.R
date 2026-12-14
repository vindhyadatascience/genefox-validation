# Kaplan-Meier median survival vs survival's quantile.survfit / print.survfit rule.
#
# R call: quantile(survfit(Surv(time, status) ~ 1), probs = 0.5, conf.int = FALSE)
#   (survival 3.8.6; the same median print(survfit) shows). Where the curve sits EXACTLY at
#   0.5 over a flat segment, R (like SAS) returns the MIDPOINT of that segment, ending at the
#   next event time or, if none, the last observed time. A curve that never reaches 0.5 has
#   median NA.
# The tests pin medians in years: GeneFox computes in days and divides by 365.25. Both
#   quantile(fit in days) / 365.25 and quantile(fit in years) are shown below; the check uses
#   the form the test's comment names.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/km_median.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))

km_median <- function(time, status) {
  unname(quantile(survfit(Surv(time, status) ~ 1), probs = 0.5, conf.int = FALSE))
}

## ---------------------------------------------------------------------------------------
section("LB11k fixture A: White / Asian medians (SurvivalRunnerTests.swift)")
days <- c(120,700,300,1100,430,150,900,600,410,660,495,300,1300,90,550,1025,
          520,700,1450,380,1500,1900,260,820,640,1210,75,1730,455,980)
dead <- c(1,0,1,0,1,1,0,1,1,1,0,1,0,1,1,1, 0,1,0,1,1,0,1,0,1,0,1,1,0,1)
g <- factor(c(rep("White", 16), rep("Asian", 14)), levels = c("White", "Asian"))
print(survfit(Surv(days, dead) ~ g))
w <- km_median(days[g == "White"], dead[g == "White"])
a <- km_median(days[g == "Asian"], dead[g == "Asian"])
show("median days White, Asian", c(w, a))
F <- "FoxKit/Tests/FoxCoreTests/SurvivalRunnerTests.swift"
# The test's literal is the expression 550.0 / 365.25 (and 1500.0 / 365.25); quoted as such.
check(paste0(F, ":379"), "median yr White (550/365.25)", w / 365.25, format(550 / 365.25, digits = 17), 1e-12)
check(paste0(F, ":380"), "median yr Asian (1500/365.25)", a / 365.25, format(1500 / 365.25, digits = 17), 1e-12)

## ---------------------------------------------------------------------------------------
section("LB11m signature survival fixture: High / Low medians in years (SignatureRunnerTests.swift)")
score <- c(1.62, 1.85, -0.40, 2.10, 0.95, -1.20, 0.30, 1.40, -0.75, 1.10, 0.55, 1.35,
           -0.60, 0.25, 0.80, 1.95, -0.90, 0.20, 1.25, -0.30, 0.65, 1.70, -1.05, 0.40)
sdays <- c(120, 1500, 300, 2200, 860, 150, 1800, 600, 410, 1320, 990, 300,
           2600, 90, 1100, 2050, 520, 700, 1450, 380, 1500, 1900, 260, 820)
sdead <- c(1,0,1,0,1,1,0,1,1,1,0,1, 0,1,1,1,0,1,0,1,1,0,1,0)
grp <- factor(ifelse(score > median(score), "High", "Low"), levels = c("High", "Low"))
# As the test's doc comment states it: survfit(Surv(days / 365.25, dead) ~ grp).
print(survfit(Surv(sdays / 365.25, sdead) ~ grp))
hi_y <- km_median(sdays[grp == "High"] / 365.25, sdead[grp == "High"])
lo_y <- km_median(sdays[grp == "Low"] / 365.25, sdead[grp == "Low"])
show("median yr High, Low (fit in years)", c(hi_y, lo_y))
show("median days High, Low (fit in days)",
     c(km_median(sdays[grp == "High"], sdead[grp == "High"]),
       km_median(sdays[grp == "Low"], sdead[grp == "Low"])))
G <- "FoxKit/Tests/FoxCoreTests/SignatureRunnerTests.swift"
check(paste0(G, ":583"), "median yr High", hi_y, "3.8603696098562628", 1e-12)
check(paste0(G, ":584"), "median yr Low", lo_y, "1.5195071868583163", 1e-12)

## ---------------------------------------------------------------------------------------
section("Median edge cases, in days (SignatureRunnerTests.kaplanMeierMedianMatchesR)")
cases <- list(
  list(626, c(1, 2, 3, 4),    c(1, 1, 1, 1),    "2.5", "flat at 0.5, then a drop: midpoint"),
  list(628, c(1, 2, 3, 4),    c(1, 1, 0, 0),    "3.0", "flat at 0.5 to the end: midpoint with last time"),
  list(630, c(1, 2, 5, 9),    c(1, 1, 0, 1),    "5.5", "a censoring inside the flat segment"),
  list(632, c(1, 2, 3, 4),    c(1, 0, 0, 0),    NA,    "never reaches 0.5 -> NA (test expects nil)"),
  list(634, c(1, 2, 3),       c(1, 1, 1),       "2.0", "passes 0.5 without sitting on it"),
  list(635, c(1, 2, 3, 4, 6), c(1, 0, 1, 0, 1), "6.0", "passes 0.5 without sitting on it"),
  list(637, c(1, 1, 2, 2),    c(1, 1, 1, 1),    "1.5", "tied deaths landing exactly on 0.5"))
for (k in cases) {
  m <- km_median(k[[2]], k[[3]])
  show(k[[5]], m)
  if (is.na(k[[4]])) {
    check(paste0(G, ":", k[[1]]), "median is NA (nil)", as.numeric(is.na(m)), "1", kind = "exact")
  } else {
    check(paste0(G, ":", k[[1]]), "median (days)", m, k[[4]], 1e-9)
  }
}

## ---------------------------------------------------------------------------------------
section("AnchorTests.kaplanMeierDiscardsInvalidTimesFromCurveAndStats (Tests/LocusTests)")
# The valid records only: GeneFox discards the -1, NaN and Inf times before the KM
# (the test asserts total == 2); R is given the two valid records directly.
m <- km_median(c(100, 200), c(1, 0))
show("median days", m)
check("Tests/LocusTests/AnchorTests.swift:353", "median yr (150/365.25)", m / 365.25,
      format(150 / 365.25, digits = 17), 1e-12, "lt")

## ---------------------------------------------------------------------------------------
section("RNABrowser-327.1 KM-MEDIAN-CI: the median's 95% CI (SurvivalCompletenessTests.swift)")
# R call: quantile(survfit(Surv(t, e) ~ 1), probs = 0.5, conf.int = TRUE), survfit's defaults
#   conf.type = "log", conf.int = 0.95: the Greenwood band exp(log S -/+ qnorm(.975) se) on
#   std.err = sqrt(cumsum(d / (n (n - d)))), upper capped at 1, NA where S = 0. The lower
#   limit is findq() on 1 - lower, the upper limit findq() on 1 - upper, with the median's own
#   rule (tolerance, flat-segment midpoint, last observed time). NA = not reached (nil).
# The tests check the limits in DAYS (kaplanMeierMedianInterval) to 1e-9, and in years
#   (SurvivalStat.medianLowerYears / medianUpperYears = days / 365.25) to 1e-12.
kmci <- function(time, status) {
  r <- quantile(survfit(Surv(time, status) ~ 1), probs = 0.5, conf.int = TRUE)
  c(median = unname(r$quantile), lower = unname(r$lower), upper = unname(r$upper))
}
C <- "FoxKit/Tests/FoxCoreTests/SurvivalCompletenessTests.swift"
na <- function(line, what, x) check(paste0(C, ":", line), paste(what, "is NA (nil)"), as.numeric(is.na(x)), "1", kind = "exact")
# LB11k fixture A arms (days / dead as in the first section).
wci <- kmci(days[g == "White"], dead[g == "White"]); show("White median, lower, upper", wci)
aci <- kmci(days[g == "Asian"], dead[g == "Asian"]); show("Asian median, lower, upper", aci)
check(paste0(C, ":185"), "White lower (days)", wci[["lower"]], "300.0", 1e-9)
na(186, "White upper", wci[["upper"]])
check(paste0(C, ":188"), "Asian lower (days)", aci[["lower"]], "640.0", 1e-9)
na(189, "Asian upper", aci[["upper"]])
check(paste0(C, ":192"), "White median yr (550/365.25)", wci[["median"]] / 365.25, format(550 / 365.25, digits = 17), 1e-12)
check(paste0(C, ":193"), "White lower yr (300/365.25)", wci[["lower"]] / 365.25, format(300 / 365.25, digits = 17), 1e-12)
na(194, "White upper (years)", wci[["upper"]])
# Ties: tied deaths at 2, 3, 6, 9, 12; censorings tied with deaths at 3 and 12.
t3 <- c(2, 2, 3, 3, 3, 5, 6, 6, 8, 9, 9, 11, 12, 12, 15); e3 <- c(1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 0)
tci <- kmci(t3, e3); show("ties median, lower, upper", tci)
check(paste0(C, ":202"), "ties lower (days)", tci[["lower"]], "5.0", 1e-9)
na(203, "ties upper", tci[["upper"]])
t7 <- c(1, 1, 2, 2); e7 <- c(1, 1, 1, 1)
t7ci <- kmci(t7, e7); show("tied deaths to zero: median, lower, upper", t7ci)
check(paste0(C, ":205"), "tied-to-zero lower (days)", t7ci[["lower"]], "1.0", 1e-9)
na(206, "tied-to-zero upper", t7ci[["upper"]])
# Forty patients at 30-day steps, every fourth censored: all three limits reached.
t40 <- 30 * (1:40); e40 <- as.numeric((1:40) %% 4 != 0)
fci <- kmci(t40, e40); show("forty median, lower, upper", fci)
check(paste0(C, ":212"), "forty lower (days)", fci[["lower"]], "540.0", 1e-9)
check(paste0(C, ":213"), "forty upper (days)", fci[["upper"]], "990.0", 1e-9)
check(paste0(C, ":215"), "forty median yr (750/365.25)", fci[["median"]] / 365.25, format(750 / 365.25, digits = 17), 1e-12)
check(paste0(C, ":216"), "forty upper yr (990/365.25)", fci[["upper"]] / 365.25, format(990 / 365.25, digits = 17), 1e-12)
# Six deaths: S = 0.5 exactly from day 3 (median 3.5), S = 0 at day 6 (band NA).
zci <- kmci(1:6, rep(1, 6)); show("to zero median, lower, upper", zci)
check(paste0(C, ":222"), "to-zero lower (days)", zci[["lower"]], "2.0", 1e-9)
na(223, "to-zero upper", zci[["upper"]])
# Median not reached, lower limit reached.
oci <- kmci(1:10, c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0)); show("lower-only median, lower, upper", oci)
check(paste0(C, ":225"), "lower-only lower (days)", oci[["lower"]], "3.0", 1e-9)
na(226, "lower-only upper", oci[["upper"]])
na(228, "lower-only median", oci[["median"]])
# A non-monotone capped upper band: 1 - upper is 0.5523 at day 53 and 0.5465 at day 59;
# approx() inside findq orders by value, so R's upper limit is 59 (a first-crossing scan
# would say 53).
t8 <- c(4, 4, 5, 6, 10, 11, 12, 13, 19, 20, 25, 26, 31, 31, 32, 33, 34, 34, 40, 42, 48, 53, 54, 59, 60)
e8 <- c(1, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1)
f8 <- survfit(Surv(t8, e8) ~ 1)
show("non-monotone: 1 - upper at 53, 54, 59", 1 - f8$upper[f8$time %in% c(53, 54, 59)])
nci <- kmci(t8, e8); show("non-monotone median, lower, upper", nci)
check(paste0(C, ":235"), "non-monotone lower (days)", nci[["lower"]], "20.0", 1e-9)
check(paste0(C, ":236"), "non-monotone upper (days)", nci[["upper"]], "59.0", 1e-9)
check(paste0(C, ":238"), "non-monotone median yr (32/365.25)", nci[["median"]] / 365.25, format(32 / 365.25, digits = 17), 1e-12)
# The Greenwood band itself, on the six-death fixture.
f5 <- survfit(Surv(1:6, rep(1, 6)) ~ 1)
show("std.err", f5$std.err); show("lower", f5$lower); show("upper", f5$upper)
check(paste0(C, ":245"), "std.err (log scale) at t=1", f5$std.err[1], "0.18257418583505536", 1e-12)
check(paste0(C, ":246"), "lower at t=1", f5$lower[1], "0.582654795477139609", 1e-12)
check(paste0(C, ":247"), "upper at t=1 (capped)", f5$upper[1], "1.0", 1e-15)
check(paste0(C, ":248"), "std.err (log scale) at t=5", f5$std.err[5], "0.91287092917527690", 1e-12)
check(paste0(C, ":249"), "lower at t=5", f5$lower[5], "0.027849128299274488", 1e-12)
check(paste0(C, ":250"), "upper at t=5", f5$upper[5], "0.99743796212470426", 1e-12)
na(252, "lower at t=6 (S = 0)", f5$lower[6])
na(253, "upper at t=6 (S = 0)", f5$upper[6])
# The k = 3 categorical fixture's medians (logrank_survdiff.R has its test).
wd <- c(150, 320, 410, 600, 720, 880, 1010, 1200, 1350, 1500, 1800, 2100); we <- c(1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1)
bd <- c(90, 200, 260, 330, 450, 520, 700, 940, 1100, 1300); be <- c(1, 1, 1, 0, 1, 1, 1, 0, 1, 0)
ad <- c(400, 650, 900, 1200, 1400, 1700, 1950, 2300, 2600); ae <- c(1, 0, 1, 0, 0, 1, 0, 1, 0)
kw <- kmci(wd, we); kb <- kmci(bd, be); ka <- kmci(ad, ae)
show("White / Black / Asian median, lower, upper", c(kw, kb, ka))
check(paste0(C, ":463"), "White lower yr (720/365.25)", kw[["lower"]] / 365.25, format(720 / 365.25, digits = 17), 1e-12)
check(paste0(C, ":464"), "Black lower yr (260/365.25)", kb[["lower"]] / 365.25, format(260 / 365.25, digits = 17), 1e-12)
check(paste0(C, ":465"), "Asian lower yr (1700/365.25)", ka[["lower"]] / 365.25, format(1700 / 365.25, digits = 17), 1e-12)
na(466, "Asian upper", ka[["upper"]])

report()
