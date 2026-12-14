# Survival-figure number-at-risk table: survminer ggsurvplot(risk.table = TRUE)'s numbers,
# computed with survival's summary.survfit without requiring survminer.
# n.risk is #{T >= t}; events and censors at t remain in the risk set.
# Times and breaks are in years, matching FoxSurvivalRiskTableTests.
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/km_risktable.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))

arm <- data.frame(t = c(1, 2, 2, 2.5, 3), s = c(1, 1, 1, 0, 1))
breaks <- c(0, 1, 2, 3)
fit <- survfit(Surv(t, s) ~ 1, data = arm)
risks <- summary(fit, times = breaks, extend = TRUE)$n.risk
section("riskCountsMatchTiedEventsAndAxisTicks: arm A")
show("breaks (years)", breaks)
show("A n.risk", risks)
for (i in seq_along(breaks)) {
  check("FoxKit/Tests/FoxCoreTests/FoxSurvivalRiskTableTests.swift", sprintf("A n.risk @ %g yr", breaks[i]),
        risks[i], as.character(c(5, 5, 4, 1)[i]), kind = "exact")
}
report()
