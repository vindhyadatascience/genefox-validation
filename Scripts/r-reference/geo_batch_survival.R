# RNABrowser-327.16: GEO uses the ordinary TCGA two-arm companions.
# Run: Rscript --vanilla Scripts/r-reference/geo_batch_survival.R
source("Scripts/r-reference/_common.R")
library(survival)
W <- "FoxKit/Tests/FoxCoreTests/GEOExpressionPlotRunnerTests.swift:geoCoxMediansEventsAndReproductionAgreeWithR"
high <- data.frame(time = c(5, 8, 8, 12, 15, 20, 25, 30, 35, 40),
                   event = c(1, 1, 1, 1, 0, 1, 1, 0, 1, 0), high = 1)
low <- data.frame(time = c(10, 18, 22, 22, 30, 33, 40, 45, 50, 60),
                  event = c(0, 1, 1, 0, 1, 0, 1, 0, 1, 0), high = 0)
d <- rbind(high, low)
fit <- coxph(Surv(time, event) ~ high, d, ties = "breslow")
ph <- cox.zph(fit, transform = "rank")
km <- survfit(Surv(time, event) ~ high, d)
sd <- survdiff(Surv(time, event) ~ factor(high, levels = c(1, 0)), d)
check(W, "Cox log HR", unname(coef(fit)), "1.065213273167233", 1e-7, "lt")
check(W, "Cox SE", sqrt(unname(vcov(fit))), "0.637294002444054", 1e-7, "lt")
check(W, "high n", nrow(high), "10", kind = "exact")
check(W, "high events", sum(high$event), "7", kind = "exact")
check(W, "low events", sum(low$event), "5", kind = "exact")
check(W, "high median days", unname(summary(km)$table[2, "median"]), "20", kind = "exact")
check(W, "low median days", unname(summary(km)$table[1, "median"]), "40", kind = "exact")
show("Cox HR and 95% Wald CI", exp(c(coef(fit), confint(fit))))
show("Cox Wald p", summary(fit)$coefficients[1, "Pr(>|z|)"])
show("PH chi-square and p (rank time)", ph$table[1, c("chisq", "p")])
show("High log-rank O-E and z", c(sd$obs[1] - sd$exp[1], (sd$obs[1] - sd$exp[1]) / sqrt(sd$var[1, 1])))
# K-group, trend and categorical production exports are executed against the
# Swift results in FoxNativeHostTests/SurvivalCompletenessRAgreementTests.swift.
if (report() != 0) quit(status = 1)
