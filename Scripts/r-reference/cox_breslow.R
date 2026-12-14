# Cox proportional hazards with Breslow ties vs survival::coxph, and its proportional-hazards
# test vs survival::cox.zph.
#
# RNABrowser-327.2 adds summary(fit): coefficients[, "z"] and [, "Pr(>|z|)"] (Wald), logtest
#   (likelihood ratio), sctest (score = log-rank under Breslow ties), and fit$n, fit$nevent.
#
# R calls:
#   fit <- coxph(Surv(time, status) ~ x, ties = "breslow")   # x = 1 for GeneFox's group 1
#     (R's DEFAULT is ties = "efron"; GeneFox fits Breslow, so the option is required.)
#   beta = coef(fit); se = sqrt(vcov(fit)); HR = exp(beta);
#   95% CI = exp(beta -/+ qnorm(0.975) * se)  (what summary(fit)$conf.int prints)
#   zph <- cox.zph(fit, transform = "rank", terms = FALSE); chisq, p from zph$table
#     (R's DEFAULT transform is "km"; GeneFox uses the rank transform.)
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/cox_breslow.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))

cox <- function(time, status, x) {
  fit <- coxph(Surv(time, status) ~ x, ties = "breslow")
  beta <- unname(coef(fit)); se <- unname(sqrt(diag(vcov(fit))))
  z <- qnorm(0.975)
  zph <- cox.zph(fit, transform = "rank", terms = FALSE)
  print(fit); print(zph)
  sm <- summary(fit)
  out <- list(beta = beta, se = se, hr = exp(beta),
              lo = exp(beta - z * se), hi = exp(beta + z * se),
              ph_chisq = unname(zph$table["x", "chisq"]),
              ph_p = unname(zph$table["x", "p"]),
              # RNABrowser-327.2: the model's tests of beta = 0, n and nevent.
              wald_z = unname(sm$coefficients[1, "z"]),
              wald_p = unname(sm$coefficients[1, "Pr(>|z|)"]),
              lr = unname(sm$logtest["test"]), lr_p = unname(sm$logtest["pvalue"]),
              score = unname(sm$sctest["test"]), score_p = unname(sm$sctest["pvalue"]),
              n = fit$n, nevent = fit$nevent)
  for (n in names(out)) show(n, out[[n]])
  out
}

## ---------------------------------------------------------------------------------------
section("LB11m signature survival fixture: High v Low at the median (SignatureRunnerTests.swift)")
# Inputs copied verbatim from LB11mSignatureFixture.survivalScores / survivalDays / survivalDead.
score <- c(1.62, 1.85, -0.40, 2.10, 0.95, -1.20, 0.30, 1.40, -0.75, 1.10, 0.55, 1.35,
           -0.60, 0.25, 0.80, 1.95, -0.90, 0.20, 1.25, -0.30, 0.65, 1.70, -1.05, 0.40)
days <- c(120, 1500, 300, 2200, 860, 150, 1800, 600, 410, 1320, 990, 300,
          2600, 90, 1100, 2050, 520, 700, 1450, 380, 1500, 1900, 260, 820)
dead <- c(1,0,1,0,1,1,0,1,1,1,0,1, 0,1,1,1,0,1,0,1,1,0,1,0)
isHigh <- as.numeric(score > median(score))   # GeneFox's median split: High = score > median
s <- cox(days, dead, isHigh)
G <- "FoxKit/Tests/FoxCoreTests/SignatureRunnerTests.swift"
check(paste0(G, ":593"), "log HR (High v Low)", s$beta, "-0.37504623311199925", 1e-8)
check(paste0(G, ":594"), "se(log HR)", s$se, "0.53015631282233089", 1e-8)
check(paste0(G, ":595"), "HR", s$hr, "0.68725750400329932", 1e-8)
check(paste0(G, ":596"), "95% CI low", s$lo, "0.24313619669629122", 1e-8)
check(paste0(G, ":597"), "95% CI high", s$hi, "1.9426267385388023", 1e-8)
check(paste0(G, ":599"), "cox.zph chisq (rank)", s$ph_chisq, "2.4849869812971961", 1e-6)
check(paste0(G, ":600"), "cox.zph p (rank)", s$ph_p, "0.11493729943878858", 1e-6)
check(paste0(G, ":657"), "HR (PanCan endpoint)", s$hr, "0.68725750400329932", 1e-8)

## ---------------------------------------------------------------------------------------
section("CoxRegressionTests tiedCensoredFixture: 4 v 4 (Tests/LocusTests)")
# Inputs copied verbatim from CoxRegressionTests.tiedCensoredFixture(); x = 1 for group1.
t1 <- c(2, 2, 2, 9); e1 <- c(1, 1, 1, 0)
t2 <- c(5, 6, 7, 9); e2 <- c(1, 1, 1, 0)
c1 <- cox(c(t1, t2), c(e1, e2), c(rep(1, 4), rep(0, 4)))
C <- "Tests/LocusTests/CoxRegressionTests.swift"
# requireClose: |actual - expected| <= 1e-7 * max(|expected|, 1)
check(paste0(C, ":110"), "log HR", c1$beta, "0.52465188336071533", 1e-7, "relmax1")
check(paste0(C, ":111"), "se(log HR)", c1$se, "0.84874435030088402", 1e-7, "relmax1")
check(paste0(C, ":112"), "HR", c1$hr, "1.6898704739433521", 1e-7, "relmax1")
check(paste0(C, ":113"), "95% CI low", c1$lo, "0.3201849519490011", 1e-7, "relmax1")
check(paste0(C, ":114"), "95% CI high", c1$hi, "8.9187895974585913", 1e-7, "relmax1")
check(paste0(C, ":115"), "cox.zph chisq (rank)", c1$ph_chisq, "3.3251735372171991", 1e-7, "relmax1")
check(paste0(C, ":116"), "cox.zph p (rank)", c1$ph_p, "0.068226813846925985", 1e-7, "relmax1")

## ---------------------------------------------------------------------------------------
section("CoxRegressionTests secondRReferenceAnchorsMixedTiesAndCensoring: 10 v 10 (Tests/LocusTests)")
t1 <- c(1, 2, 2, 4, 5, 7, 8, 8, 10, 12)
e1 <- c(1, 1, 0, 1, 0, 1, 1, 0, 1, 0)
t2 <- c(1, 3, 3, 4, 6, 6, 9, 11, 11, 13)
e2 <- c(0, 1, 1, 0, 1, 0, 1, 1, 0, 1)
c2 <- cox(c(t1, t2), c(e1, e2), c(rep(1, 10), rep(0, 10)))
check(paste0(C, ":158"), "log HR", c2$beta, "0.42566539857801916", 1e-7, "relmax1")
check(paste0(C, ":159"), "se(log HR)", c2$se, "0.61507533145791304", 1e-7, "relmax1")
check(paste0(C, ":160"), "HR", c2$hr, "1.5306085456457998", 1e-7, "relmax1")
check(paste0(C, ":161"), "95% CI low", c2$lo, "0.45847014731570962", 1e-7, "relmax1")
check(paste0(C, ":162"), "95% CI high", c2$hi, "5.1099565232775959", 1e-7, "relmax1")
check(paste0(C, ":163"), "cox.zph chisq (rank)", c2$ph_chisq, "0.054937615638723285", 1e-7, "relmax1")
check(paste0(C, ":164"), "cox.zph p (rank)", c2$ph_p, "0.81468397072309806", 1e-7, "relmax1")

## ---------------------------------------------------------------------------------------
section("SurvivalScriptEmitterTests fixture: 10 High v 10 Low (Tests/LocusTests)")
hi_t <- c(5, 8, 8, 12, 15, 20, 25, 30, 35, 40); hi_e <- c(1,1,1,1,0,1,1,0,1,0)
lo_t <- c(10, 18, 22, 22, 30, 33, 40, 45, 50, 60); lo_e <- c(0,1,1,0,1,0,1,0,1,0)
c3 <- cox(c(hi_t, lo_t), c(hi_e, lo_e), c(rep(1, 10), rep(0, 10)))
efron <- coxph(Surv(c(hi_t, lo_t), c(hi_e, lo_e)) ~ c(rep(1, 10), rep(0, 10)))
show("HR under R's default ties = \"efron\" (for contrast)", exp(unname(coef(efron))))
H <- "Tests/LocusTests/SurvivalScriptEmitterTests.swift"
# The test pins GeneFox's own estimate (1.0652132756) and records R's as 1.0652132732.
check(paste0(H, ":81"), "log HR (GeneFox literal)", c3$beta, "1.0652132756", 1e-7, "lt")
check(paste0(H, ":82"), "se(log HR) (GeneFox literal)", c3$se, "0.6372940026", 1e-7, "lt")

## ---------------------------------------------------------------------------------------
section("RNABrowser-327.2 COX-P: Wald z / p, LR and score tests, n, nevent (CoxInferenceTests.swift)")
K <- "FoxKit/Tests/FoxCoreTests/CoxInferenceTests.swift"
pin <- function(fit, lines, tol_wald, tol_score) {
  check(paste0(K, ":", lines[1]), "Wald z", fit$wald_z, lines[[9]], tol_wald)
  check(paste0(K, ":", lines[2]), "Wald p", fit$wald_p, lines[[10]], tol_wald)
  check(paste0(K, ":", lines[3]), "LR chisq", fit$lr, lines[[11]], tol_wald)
  check(paste0(K, ":", lines[4]), "LR p", fit$lr_p, lines[[12]], tol_wald)
  check(paste0(K, ":", lines[5]), "score chisq", fit$score, lines[[13]], tol_score)
  check(paste0(K, ":", lines[6]), "score p", fit$score_p, lines[[14]], tol_score)
  if (!is.na(lines[7])) check(paste0(K, ":", lines[7]), "n", fit$n, lines[[15]], kind = "exact")
  if (!is.na(lines[8])) check(paste0(K, ":", lines[8]), "nevent", fit$nevent, lines[[16]], kind = "exact")
}
pin(s, list(59, 60, 61, 62, 63, 64, 65, 66, "-0.70742576112205413", "0.47930193260468745",
            "0.49455630370486858", "0.48190185109421241", "0.50562691243316515", "0.47703808485111310",
            "24", "15"), 1e-8, 1e-8)
pin(c1, list(75, 76, 77, 78, 79, 80, 81, 82, "0.61815066359466631", "0.53647602828650764",
             "0.37915765058848194", "0.53805439256571630", "0.38918122500526214", "0.53273009884261646",
             "8", "6"), 1e-7, 1e-12)
pin(c2, list(91, 92, 93, 94, 95, 96, 97, 98, "0.69205408964957915", "0.48890336160612086",
             "0.48186487010513446", "0.48757881921367979", "0.48561196364425779", "0.48589126400865468",
             "20", "12"), 1e-7, 1e-12)
pin(c3, list(107, 108, 109, 110, 111, 112, NA, NA, "1.671462887111410556", "0.094630283375187557",
             "2.941328860629461417", "0.086339675524242404", "3.042980122031425427", "0.081086929591179496",
             "", ""), 1e-7, 1e-12)
check(paste0(K, ":144"), "export Wald p (signature)", s$wald_p, "0.47930193260468745", 1e-8)
check(paste0(K, ":145"), "export LR chisq (signature)", s$lr, "0.49455630370486858", 1e-8)
check(paste0(K, ":146"), "export score p (signature)", s$score_p, "0.47703808485111310", 1e-8)
check(paste0(K, ":147"), "export n (signature)", s$n, "24", kind = "exact")
check(paste0(K, ":148"), "export nevent (signature)", s$nevent, "15", kind = "exact")
# A separated fit: group 1 dies at days 1-3 before group 2 (censored 10-12) has an event.
# coxph's beta diverges (it warns), so GeneFox reports no Wald or LR test; the score test at
# beta = 0 is still defined.
sep <- suppressWarnings(coxph(Surv(c(1, 2, 3, 10, 11, 12), c(1, 1, 1, 0, 0, 0)) ~ c(1, 1, 1, 0, 0, 0), ties = "breslow"))
ssep <- suppressWarnings(summary(sep))
show("separated: beta (diverging), score test", c(unname(coef(sep)), unname(ssep$sctest["test"])))
check(paste0(K, ":125"), "separated: score chisq", unname(ssep$sctest["test"]), "5.05166051660516668", 1e-12)
check(paste0(K, ":126"), "separated: score p", unname(ssep$sctest["pvalue"]), "0.02460234995364172", 1e-12)
check(paste0(K, ":127"), "separated: n", sep$n, "6", kind = "exact")
check(paste0(K, ":128"), "separated: nevent", sep$nevent, "3", kind = "exact")

report()
